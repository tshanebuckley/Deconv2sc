# Per cancer: query = the CELLxGENE dataset with the most kept T cells; three
# depth1 signatures fitted on the SAME held-out pseudo-bulk from that dataset:
#   TCM all      - the cancer's TCM tumour cells, as in the benchmark
#   TCM filtered - TCM cells that pass the same scGate gate and ProjecTILs
#                  confidence >= 0.5 when projected onto the TCM reference
#                  (each keeps its own TCM label): the query's selection rule
#   query        - half of the dataset's own kept cells (harmonised upper bound)
# Usage (R): W <- "<work folder>"; source("run_largest_dataset.R")
suppressPackageStartupMessages({ library(Seurat); library(tidyverse) })
REPO <- file.path(W, "repos/Deconv2sc"); B <- file.path(REPO, "R/Deconv2sc/benchmark/compass")
source(file.path(B, "scripts/census_benchmark.R")); source_pipeline(REPO); source(file.path(B, "scripts/score_tree_vs_raw.R"))
lt_opt <- yaml::read_yaml(file.path(B, "steps/label_transfer.yml"))
lt_opt$gate$scgate_db <- file.path(W, "scgate_db"); lt_opt$projection$ncores <- 1; lt_opt$reference$min_cells_per_state <- 1
if (exists("REF_CAP")) lt_opt$reference$max_cells_per_state <- REF_CAP   # smaller self-projection reference for big cancers (memory)
mo <- yaml::read_yaml(file.path(B, "methods/compass.yml")); mo$markers$cores <- 1; scoring <- yaml::read_yaml(file.path(B, "steps/scoring.yml"))
OUT <- file.path(W, "census_run/largest"); dir.create(OUT, showWarnings = FALSE)
CANCERS <- if (exists("CANCERS")) CANCERS else c("STAD", "HNSC", "OV", "NSCLC", "BRCA", "CRC", "GBM")
src <- function(k) {
  small <- k %in% c("STAD", "HNSC")
  list(pull = file.path(W, "census_run", if (k %in% c("STAD", "HNSC", "OV")) "pull" else "pull10x", paste0(k, "_census.rds")),
       lab = file.path(W, if (small) "census_run/nomin/label" else "census_run/large/label", k, "labels.tsv"),
       tcm_mk = file.path(W, if (small) "census_run/nomin/fit" else "census_run/large/fit", k, "depth1/markers_raw.rds"))
}
resf <- file.path(W, "census_run/results/largest_dataset_signatures.csv")
res <- if (file.exists(resf)) list(readr::read_csv(resf, show_col_types = FALSE) |> dplyr::filter(!cancer %in% CANCERS)) else list()
logf <- file.path(OUT, "log.tsv")
for (k in CANCERS) {
  t0 <- Sys.time(); s <- src(k); d <- file.path(OUT, k); dir.create(d, showWarnings = FALSE)
  # 1. largest dataset by kept T cells
  q <- readRDS(s$pull); lab <- read_tsv(s$lab, show_col_types = FALSE) |> filter(kept, cell %in% colnames(q))
  lab$dataset <- as.character(q$dataset_id[match(lab$cell, colnames(q))])
  big <- names(which.max(table(lab$dataset))); lab <- filter(lab, dataset == big)
  n <- table(lab$depth1); lab <- filter(lab, depth1 %in% names(n)[n >= 20])
  set.seed(1); lab <- lab |> group_by(depth1) |> mutate(half = sample(rep(c("sig", "test"), length.out = n()))) |> ungroup()
  write_tsv(lab, file.path(d, "query_cells.tsv"))
  q <- subset(q, cells = lab$cell); q$h_label <- lab$depth1[match(colnames(q), lab$cell)]
  qa <- subset(q, cells = lab$cell[lab$half == "sig"]); qb <- subset(q, cells = lab$cell[lab$half == "test"]); rm(q)
  fy <- file.path(d, "filters_query.yaml"); yaml::write_yaml(list(h_label = sort(unique(lab$depth1))), fy)
  mkq <- do.call(build_cell_markers, c(list(sobj.file = qa, label = "h_label", filters.file = fy), mo$markers)); saveRDS(mkq, file.path(d, "markers_query.rds"))
  sub <- setNames(qb$h_label, colnames(qb)); set.seed(42); samp <- cellGeometry::generate_samples(list(subclass_table = table(sub)), 25)
  bulk <- suppressMessages(cellGeometry::simulate_bulk(LayerData(qb, layer = "counts"), samples = samp, subclass = sub, times = 3, method = "dirichlet", alpha = 1))
  saveRDS(list(bulk = bulk, truth = as.matrix(samp), dataset = big), file.path(d, "pseudobulk.rds")); rm(qa, qb)
  # 2. TCM self-projection with the query's gate and confidence rule
  full <- readRDS("/home/tsb/claude-science/data/tcm/merged/merged.rds")
  atlas <- subset(full, cells = colnames(full)[full$CancerType == k & full$TissueType %in% TUMOUR_TISSUE]); rm(full); invisible(gc())
  pdir <- file.path(d, "tcm_pull"); dir.create(pdir, showWarnings = FALSE)
  # project in chunks of <= 4,000 cells within each batch: one 18k-cell batch ran out of memory
  tq <- atlas; tq$lineage_census <- NA_character_
  b <- as.character(tq$batch); idx <- ave(seq_along(b), b, FUN = seq_along)
  tq$dataset_id <- paste0(b, "_part", (idx - 1) %/% 4000 + 1)
  saveRDS(tq, file.path(pdir, paste0(k, "_census.rds"))); rm(tq); invisible(gc())
  sl <- label_cancer(atlas, k, pdir, file.path(d, "tcm_self"), lt_opt, res_col = "resolution_depth2", sample_col = "dataset_id")
  keep_cells <- sl$cell[sl$kept]; file.remove(file.path(pdir, paste0(k, "_census.rds")))
  cat(k, ": TCM cells", ncol(atlas), "| pass gate + conf>=0.5:", length(keep_cells), "\n")
  st1 <- names(readRDS(s$tcm_mk)$subclass_table)
  atlas <- subset(atlas, cells = keep_cells)
  fyf <- file.path(d, "filters_tcm_filtered.yaml"); yaml::write_yaml(c(context_filter(k), list(resolution_depth1 = st1)), fyf)
  mkf <- do.call(build_cell_markers, c(list(sobj.file = atlas, label = "resolution_depth1", filters.file = fyf), mo$markers)); saveRDS(mkf, file.path(d, "markers_tcm_filtered.rds"))
  rm(atlas); invisible(gc())
  # 3. fit the same held-out pseudo-bulk with the three signatures
  for (sig in c("TCM all", "TCM filtered", "query")) {
    mrds <- switch(sig, "TCM all" = s$tcm_mk, "TCM filtered" = file.path(d, "markers_tcm_filtered.rds"), query = file.path(d, "markers_query.rds"))
    fd <- file.path(d, "fit", gsub(" ", "_", sig)); dir.create(fd, showWarnings = FALSE, recursive = TRUE)
    invisible(capture.output(run_compass_fit(bulk, mrds, mo, "pseudobulk", scoring, fd, resolution = "depth1")))
    res[[length(res) + 1]] <- score_props(read_props(fd), as.matrix(samp), sig) |>
      mutate(cancer = k, dataset = big, query_cells = nrow(lab), tcm_cells_kept = length(keep_cells), .before = 1)
  }
  write_csv(bind_rows(res), resf)
  write_tsv(tibble(cancer = k, minutes = round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)), logf, append = file.exists(logf))
  cat(format(Sys.time(), "[%H:%M]"), k, "done\n")
}
