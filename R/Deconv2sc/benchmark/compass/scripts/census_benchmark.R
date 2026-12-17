# ---------------------------------------------------------------------------
# census_benchmark.R -- COMPASS on CELLxGENE T cells, one pseudo-bulk per cancer
#
# Steps (each a function; the run sources this file and calls them in order):
#   pull_cancer()        CELLxGENE Census T cells for one TCM cancer type
#   (label_cancer()      ProjecTILs onto the cancer's TCM context)
#   (pseudobulk_cancer() one depth2 pseudo-bulk; depth1 truth by summing)
#   (fit_cancer()        COMPASS at depth1 and depth2)
#   (score_all())        RMSE / Pearson / Spearman, best depth per cancer)
#
# Census release is pinned. TCM source studies (Table S1 of the TCM paper)
# that also appear in the Census are excluded by dataset or donor prefix.
# Cells labelled only "T cell" (no CD4/CD8) are pulled too; ProjecTILs gives
# them a TCM state. Each cancer's manifest records how many there were.
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(cellxgene.census)
  library(tidyverse)
  library(Matrix)
})

CENSUS_VERSION <- "2025-11-08"

# TileDB's S3 client ignores HTTP(S)_PROXY; pass the proxy explicitly when set
census_open <- function(version = CENSUS_VERSION) {
  cfg <- c("vfs.s3.region" = "us-west-2", "vfs.s3.no_sign_request" = "true")
  px <- Sys.getenv("HTTPS_PROXY", Sys.getenv("https_proxy"))
  if (nzchar(px)) {
    u <- httr2::url_parse(px)
    cfg <- c(cfg,
      "vfs.s3.proxy_scheme" = u$scheme, "vfs.s3.proxy_host" = u$hostname,
      "vfs.s3.proxy_port" = as.character(u$port %||% 80)
    )
  }
  open_soma(census_version = version, tiledbsoma_ctx = tiledbsoma::SOMAContext$new(config = cfg))
}

# TCM CancerType -> Census disease labels (release 2025-11-08)
CANCER_MAP <- list(
  NSCLC = c("lung adenocarcinoma", "squamous cell lung carcinoma", "non-small cell lung carcinoma", "lung large cell carcinoma"),
  BRCA = c(
    "breast cancer", "triple-negative breast carcinoma", "invasive ductal breast carcinoma",
    "estrogen-receptor positive breast cancer", "luminal B breast carcinoma", "invasive lobular breast carcinoma",
    "breast carcinoma", "HER2 positive breast carcinoma", "luminal A breast carcinoma", "breast mucinous carcinoma",
    "invasive tubular breast carcinoma || invasive lobular breast carcinoma"
  ),
  OV = c("malignant ovarian serous tumor", "ovarian cancer"),
  GBM = c("glioblastoma"),
  CRC = c("colorectal cancer", "colon adenocarcinoma", "colorectal carcinoma || metastatic malignant neoplasm", "colorectal neoplasm"),
  HNSC = c("oropharynx squamous cell carcinoma", "oral cavity squamous cell carcinoma", "tongue cancer"),
  STAD = c("gastric cancer"),
  BCC = c("basal cell carcinoma"),
  AML = c("acute myeloid leukemia", "acute promyelocytic leukemia"),
  SKCM = c("melanoma", "metastatic melanoma"),
  DLBCL = c("diffuse large B-cell lymphoma")
)

# TCM source studies found in the Census (dataset, or donors within an integrated atlas)
TCM_OVERLAP <- tribble(
  ~dataset_id, ~donor_prefix, ~tcm_source, ~reason,
  "99950e99-2758-41d2-b2c9-643edcdf6d82", NA, "LN_1/LN_2 (PMID 35687817)", "same study (DOI match)",
  "7b20c613-9add-43d1-87e9-defd3d9b9f8c", "^su[0-9]", "BCC (Yost, GSE123814)", "integrated ICB atlas: Yost donors",
  "b617ee1b-f8c8-4de9-b82b-e803ab93550d", "^JerbyMEL", "SKCM_1 (Jerby-Arnon, GSE115978)", "integrated myeloid atlas",
  "b617ee1b-f8c8-4de9-b82b-e803ab93550d", "^AziziBRCA", "BRCA_1 (Azizi, GSE114725)", "integrated myeloid atlas",
  "b617ee1b-f8c8-4de9-b82b-e803ab93550d", "^MaHCC", "HCC (Ma, GSE125449)", "integrated myeloid atlas",
  "1e6a6ef9-7ec9-4c90-bbfb-2ad3c3165fd1", "^Zilionis_Klein", "LC_4 (Zilionis, GSE127465)", "integrated NSCLC atlas",
  "9f222629-9e39-47d0-b83f-e08d610c7479", "lambrechts", "LC_2 (Lambrechts, E-MTAB-6149)", "HLCA: Lambrechts donors"
)
# could not be checked against TCM's in-house GBM (GSE222522)
UNVERIFIED_OVERLAP <- c("56c4912d-2bae-4b64-98f2-af8a84389208")

lineage_of <- function(ct) {
  case_when(
    str_detect(ct, "CD4") ~ "CD4",
    str_detect(ct, "CD8") ~ "CD8",
    str_detect(ct, regex("\\bT cell|T-helper|regulatory T|alpha-beta T|gamma-delta T|thymocyte|mucosal invariant",
      ignore_case = TRUE
    )) ~ "T_other",
    TRUE ~ NA_character_
  )
}

in_list <- function(col, v) sprintf("%s %%in%% c(%s)", col, paste0("'", gsub("'", "\\\\'", v), "'", collapse = ", "))

drop_tcm_overlap <- function(obs) {
  hit <- rep(FALSE, nrow(obs))
  for (i in seq_len(nrow(TCM_OVERLAP))) {
    r <- TCM_OVERLAP[i, ]
    in_ds <- obs$dataset_id == r$dataset_id
    hit <- hit | (in_ds & (is.na(r$donor_prefix) | str_detect(obs$donor_id, coalesce(r$donor_prefix, "."))))
  }
  obs[!hit, ]
}

# even across donors: each donor gets an equal share; what a small donor
# cannot fill is handed on to the rest (water-filling)
sample_even_by_donor <- function(donor, cap, seed = 1L) {
  set.seed(seed)
  n <- table(donor)
  if (sum(n) <= cap) {
    return(seq_along(donor))
  }
  take <- setNames(integer(length(n)), names(n))
  left <- cap
  open <- names(n)
  while (left > 0 && length(open)) {
    share <- max(1L, floor(left / length(open)))
    for (d in open) {
      add <- min(share, n[[d]] - take[[d]], left)
      take[[d]] <- take[[d]] + add
      left <- left - add
      if (left == 0) break
    }
    open <- open[take[open] < n[open]]
  }
  unlist(lapply(names(take)[take > 0], \(d) sample(which(donor == d), take[[d]])), use.names = FALSE)
}

# Whole-transcriptome droplet scRNA-seq, the chemistry of most of TCM. Targeted
# panels (BD Rhapsody Targeted mRNA), probe-based 10x Flex, plate-based and
# other platforms are left out; assays = NULL keeps every assay.
ASSAYS_10X <- c("10x 3' v1", "10x 3' v2", "10x 3' v3", "10x 3' transcription profiling",
                "10x 5' v1", "10x 5' v2", "10x 5' transcription profiling")

pull_cancer <- function(census, cancer, out_dir, genes, cap = 15000L, seed = 1L, assays = ASSAYS_10X) {
  obs_cols <- c(
    "soma_joinid", "dataset_id", "donor_id", "disease", "tissue_general", "tissue",
    "tissue_type", "cell_type", "assay", "suspension_type"
  )
  hs <- census$get("census_data")$get("homo_sapiens")
  obs <- hs$obs$read(
    value_filter = paste("is_primary_data == TRUE & tissue_type == 'tissue' &", in_list("disease", CANCER_MAP[[cancer]])),
    column_names = obs_cols
  )$concat() |>
    as.data.frame() |>
    as_tibble() |>
    mutate(across(-soma_joinid, as.character), lineage = lineage_of(cell_type)) |>
    filter(!is.na(lineage), is.null(assays) | assay %in% assays)
  n_before <- nrow(obs)
  obs <- drop_tcm_overlap(obs)
  n_after <- nrow(obs)
  idx <- sample_even_by_donor(obs$donor_id, cap, seed)
  obs <- obs[idx, ] |> arrange(soma_joinid)
  so <- get_seurat(census,
    organism = "Homo sapiens", obs_coords = obs$soma_joinid,
    obs_column_names = setdiff(obs_cols, "soma_joinid")
  )
  # gene symbols as row names; keep TCM's genes
  m <- LayerData(so, assay = "RNA", layer = "counts")
  feat <- so[["RNA"]][[]]
  rownames(m) <- feat$feature_name[match(rownames(m), rownames(feat))]
  m <- m[!is.na(rownames(m)) & !duplicated(rownames(m)) & rownames(m) %in% genes, ]
  md <- so[[]] |> mutate(lineage_census = lineage_of(cell_type), cancer = cancer)
  q <- SeuratObject::CreateSeuratObject(counts = m, meta.data = md)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  saveRDS(q, file.path(out_dir, paste0(cancer, "_census.rds")))
  tibble(
    cancer = cancer, census_version = CENSUS_VERSION,
    disease_labels = paste(CANCER_MAP[[cancer]], collapse = "; "),
    cells_available = n_before, cells_after_overlap = n_after,
    cells_pulled = ncol(q), genes = nrow(q),
    CD4 = sum(md$lineage_census == "CD4"), CD8 = sum(md$lineage_census == "CD8"),
    T_unlabelled = sum(md$lineage_census == "T_other"),
    uses_unlabelled_T = sum(md$lineage_census == "T_other") > 0,
    datasets = n_distinct(md$dataset_id), donors = n_distinct(md$donor_id),
    assays = paste(names(sort(table(as.character(md$assay)), decreasing = TRUE)), collapse = "; "),
    median_counts_per_cell = median(Matrix::colSums(m)),
    unverified_tcm_overlap = any(md$dataset_id %in% UNVERIFIED_OVERLAP)
  )
}


# ---------------------------------------------------------------------------
# Labelling, pseudo-bulk and COMPASS reuse the compass pipeline's own functions
# (src/compass/pipeline/lib) and Deconv2sc (R/Deconv2sc/R).
# ---------------------------------------------------------------------------
source_pipeline <- function(repo) {
  lib <- file.path(repo, "src/compass/pipeline/lib")
  for (f in c("00_utils.R", "02_context.R", "05_label_transfer.R", "14_compass.R", "21_metrics.R", "22_coverage.R")) {
    source(file.path(lib, f))
  }
  compass_load_deconv2sc(file.path(repo, "R/Deconv2sc/R"))
}

TUMOUR_TISSUE <- c("Primary tumor tissue", "Metastatic tumor tissue")
context_filter <- function(cancer) list(CancerType = cancer, TissueType = TUMOUR_TISSUE)
parent_state <- function(x) sub("\\.[0-9]+$", "", x) # depth2 "CD4_c0_Tcm.3" -> depth1 "CD4_c0_Tcm"

#' ProjecTILs labels for one cancer's CELLxGENE cells, at depth2, on the
#' cancer's TCM context (primary + metastatic tumour tissue).
#' sample_col: query column whose groups are projected separately ("donor_id" or "dataset_id").
label_cancer <- function(atlas, cancer, pull_dir, out_dir, lt_opt, res_col = "resolution_depth2", sample_col = "donor_id") {
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  ctx <- build_context_reference(atlas, context_filter(cancer), res_col, lt_opt$reference, gate = lt_opt$gate)
  q <- readRDS(file.path(pull_dir, paste0(cancer, "_census.rds")))
  q$.sample <- as.character(q[[sample_col, drop = TRUE]]) # ProjecTILs aligns each .sample to the reference separately
  lab <- project_query(q, ctx$ref, lt_opt) |>
    mutate(
      cancer = cancer, depth2 = label, depth1 = parent_state(label),
      lineage_census = q$lineage_census[match(cell, colnames(q))]
    )
  write_tsv(lab, file.path(out_dir, "labels.tsv"))
  write_tsv(ctx$summary, file.path(out_dir, "reference_summary.tsv"))
  writeLines(ctx$states, file.path(out_dir, "states_depth2.txt"))
  rm(ctx)
  gc(verbose = FALSE)
  lab
}

#' One pseudo-bulk set from the kept, labelled cells (generate_pseudo_bulk()'s
#' recipe: generate_samples() then simulate_bulk()), sampled at depth2; depth1
#' truth is the same cell counts summed by parent state.
pseudobulk_cancer <- function(cancer, pull_dir, label_dir, out_dir, n_samples = 25L, times = 3L,
                              method = "dirichlet", alpha = 1, seed = 42L, min_cells_state = 10L) {
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  q <- readRDS(file.path(pull_dir, paste0(cancer, "_census.rds")))
  lab <- read_tsv(file.path(label_dir, "labels.tsv"), show_col_types = FALSE) |> filter(kept)
  # states with very few kept cells are left out: simulate_bulk() resamples
  # within a state, and sample() on a single cell id samples 1:id instead
  n <- table(lab$depth2)
  dropped <- names(n)[n < min_cells_state]
  write_tsv(
    tibble(state = names(n), kept_cells = as.integer(n), in_pseudobulk = !names(n) %in% dropped),
    file.path(out_dir, "states_used.tsv")
  )
  lab <- filter(lab, !depth2 %in% dropped)
  if (n_distinct(lab$depth2) < 2) stop("fewer than 2 states with >= ", min_cells_state, " kept cells")
  counts <- SeuratObject::LayerData(q, layer = "counts")[, lab$cell]
  sub <- setNames(lab$depth2, lab$cell)
  set.seed(seed)
  samp <- cellGeometry::generate_samples(list(subclass_table = table(sub)), n_samples)
  bulk <- cellGeometry::simulate_bulk(counts, samples = samp, subclass = sub, times = times, method = method, alpha = alpha)
  truth2 <- as.matrix(samp)
  truth1 <- t(rowsum(t(truth2), parent_state(colnames(truth2))))
  saveRDS(list(bulk = bulk, truth = list(depth1 = truth1, depth2 = truth2)), file.path(out_dir, "pseudobulk.rds"))
  invisible(list(bulk = bulk, truth1 = truth1, truth2 = truth2))
}

#' COMPASS signature on the cancer's TCM context at one depth, then the fit.
fit_cancer <- function(atlas, cancer, depth, label_dir, pb_dir, out_dir, method_opt, scoring) {
  res_col <- paste0("resolution_", depth)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  st2 <- readLines(file.path(label_dir, "states_depth2.txt"))
  states <- if (depth == "depth2") st2 else unique(parent_state(st2))
  flt <- c(context_filter(cancer), setNames(list(states), res_col))
  fy <- file.path(out_dir, "filters.yaml")
  yaml::write_yaml(flt, fy)
  mk <- do.call(build_cell_markers, c(list(sobj.file = atlas, label = res_col, filters.file = fy), method_opt$markers))
  mrds <- file.path(out_dir, "markers_raw.rds")
  saveRDS(mk, mrds)
  pb <- readRDS(file.path(pb_dir, "pseudobulk.rds"))
  fit <- run_compass_fit(pb$bulk, mrds, method_opt, "pseudobulk", scoring, out_dir, resolution = depth)
  fit$fit <- NULL # large; the props, SEs and CIs are kept
  saveRDS(fit, file.path(out_dir, "fit.rds"))
  fit
}


# ---------------------------------------------------------------------------
# Scoring
#
# Truth is padded with zeros for every signature state that is absent from the
# pseudo-bulk, so proportion COMPASS gives to an absent state counts as error
# (the pipeline's alignment would otherwise drop those states silently).
#
# RMSE is not comparable across depths: depth2 splits the same cells over more
# states, so every proportion -- and every error -- is smaller. The depth
# comparison therefore scores depth2 estimates summed to their depth1 parents
# against the same depth1 truth ("depth2->depth1"); each depth's own score is
# reported beside it.
# ---------------------------------------------------------------------------
.metrics <- function(t, e) {
  tibble(
    rmse_pp = sqrt(mean((t - e)^2)),
    pearson_r = suppressWarnings(cor(t, e)),
    spearman_r = suppressWarnings(cor(t, e, method = "spearman")),
    n = length(t)
  )
}

.pad_truth <- function(est, truth) {
  st <- union(rownames(est), rownames(truth))
  pad <- function(m) {
    out <- matrix(0, length(st), ncol(m), dimnames = list(st, colnames(m)))
    out[rownames(m), ] <- m
    out
  }
  list(est = pad(est), truth = pad(truth))
}

score_fit <- function(est, truth_counts, label) {
  truth <- renorm_cols(t(truth_counts), 1) # states x samples, sums to 1
  a <- .pad_truth(est[, colnames(truth), drop = FALSE], truth)
  e <- a$est * 100
  tr <- a$truth * 100
  lin <- state_lineage(rownames(e))
  absent <- !rownames(e) %in% rownames(truth)
  pooled <- bind_rows(
    .metrics(as.vector(tr), as.vector(e)) |> mutate(scope = "All"),
    map(c("CD4", "CD8"), \(L) {
      k <- lin == L
      if (sum(k) < 2 || all(tr[k, ] == 0)) return(NULL)
      e2 <- sweep(e[k, , drop = FALSE], 2, pmax(colSums(e[k, , drop = FALSE]), 1e-12), "/") * 100
      t2 <- sweep(tr[k, , drop = FALSE], 2, pmax(colSums(tr[k, , drop = FALSE]), 1e-12), "/") * 100
      .metrics(as.vector(t2), as.vector(e2)) |> mutate(scope = L)
    }) |> list_rbind()
  ) |> mutate(
    level = label,
    states_scored = nrow(e), states_in_truth = sum(!absent),
    pct_on_absent_states = mean(colSums(e[absent, , drop = FALSE]))
  )
  per_state <- tibble(
    level = label, state = rownames(e), lineage = lin, in_truth = !absent,
    mean_truth = rowMeans(tr), mean_est = rowMeans(e), bias = rowMeans(e) - rowMeans(tr),
    rmse_pp = sqrt(rowMeans((tr - e)^2)),
    pearson_r = vapply(seq_len(nrow(e)), \(i) suppressWarnings(cor(tr[i, ], e[i, ])), numeric(1))
  )
  list(pooled = pooled, per_state = per_state)
}

score_cancer <- function(cancer, run_dir) {
  pb <- readRDS(file.path(run_dir, "pseudobulk", cancer, "pseudobulk.rds"))
  f1 <- readRDS(file.path(run_dir, "fit", cancer, "depth1", "fit.rds"))$props
  f2 <- readRDS(file.path(run_dir, "fit", cancer, "depth2", "fit.rds"))$props
  f2_as_1 <- rowsum(f2, parent_state(rownames(f2)))
  sc <- list(
    score_fit(f1, pb$truth$depth1, "depth1"),
    score_fit(f2, pb$truth$depth2, "depth2"),
    score_fit(f2_as_1, pb$truth$depth1, "depth2->depth1")
  )
  list(
    pooled = map(sc, "pooled") |> list_rbind() |> mutate(cancer = cancer, .before = 1),
    per_state = map(sc, "per_state") |> list_rbind() |> mutate(cancer = cancer, .before = 1)
  )
}
