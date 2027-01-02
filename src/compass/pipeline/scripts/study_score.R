#!/usr/bin/env Rscript
# study_score.R -- collect a unit-level test's outputs, score them, test them
#   Rscript study_score.R --params params.json --bundle bundle --units dir --out dir
# heldout_deconv: per-unit R2 / RMSE / r for every level x reference x target x
#   method; medians; paired Wilcoxon of each method against cellGeometry.
# sampling, generative: per-unit cell metrics and realism metrics (44_realism.R;
#   arm real_split is the real-versus-real ceiling); medians; paired Wilcoxon
#   against the test's base arm; realism_pathways.csv (median per arm x gene set).
# Writes scores.csv (one row per unit and setting), medians.csv, tests.csv,
# summary.md, realism_nn.csv.gz (sampling, generative) and test.json. Figures are
# drawn by scripts/figures/benchmark<N>_*.R from these files, not here.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "_bootstrap.R"))
lib_source(c("40_study_io.R", "42_study_score.R", "44_realism.R"))

# A gene with one value in every cell of both samples (e.g. 0 throughout) carries no
# information about which sample a cell is from, but its zero spread stops prcomp() in
# cv_auc(). Leave such genes out; with none, the AUC is unchanged. Done here and not in
# lib/42_study_score.R because a change in lib/4*.R reruns every finished task, GPU steps included.
cv_auc <- local({
  auc <- cv_auc
  function(A, B, ...) {
    varies <- apply(rbind(A, B), 2, function(x) any(x != x[1]))
    auc(A[, varies, drop = FALSE], B[, varies, drop = FALSE], ...)
  }
})

p <- PARAMS; t <- p$test; out <- getarg("--out")
ud <- list.dirs(getarg("--units"), recursive = FALSE)
rd <- function(f) dplyr::bind_rows(lapply(file.path(ud, f), function(x) if (file.exists(x)) readr::read_csv(x, show_col_types = FALSE, col_types = readr::cols(unit = "c"))))
say("score: ", t$id, " (", t$type, "), ", length(ud), " units")

if (t$type == "heldout_deconv") {
  est <- rd("estimates.csv"); truth <- rd("truth.csv")
  if (!"draw" %in% names(est)) est$draw <- 1L
  keys <- c("unit", "level", "reference", "target", "method", "draw", "sample")
  # one score per unit and draw; a unit's score = the median over its draws, with the range
  sd <- unit_scores(est, truth, keys)
  readr::write_csv(sd, file.path(out, "scores_by_draw.csv"))
  # each sample's estimate (mean over draws) beside its unit's single-cell proportion, per state:
  # the Benchmark 1 per-state and scatter figures
  tr <- dplyr::select(truth, dplyr::any_of(c("unit", "level", "state")), truth = prop)
  se <- est |> dplyr::group_by(unit, level, reference, target, method, sample, state) |>
    dplyr::summarise(est = mean(est), .groups = "drop") |>
    dplyr::left_join(tr, by = intersect(c("unit", "level", "state"), names(tr))) |>
    dplyr::mutate(truth = tidyr::replace_na(truth, 0))
  readr::write_csv(se, file.path(out, "state_estimates.csv.gz"))
  sc <- sd |> dplyr::group_by(unit, level, reference, target, method) |>
    dplyr::summarise(r2_min = min(r2), r2_max = max(r2), n_draws = dplyr::n(),
                     dplyr::across(c(r2, rmse, r), stats::median), n_samples = n_samples[1], .groups = "drop")
  groups <- c("level", "reference", "target"); by <- "method"; base <- "cellGeometry"
  metrics <- c("r2", "rmse", "r"); lower <- "rmse"
  runtime <- est |> dplyr::distinct(unit, level, reference, target, method, seconds) |>
    dplyr::group_by(method) |> dplyr::summarise(median_seconds = stats::median(seconds, na.rm = TRUE))
  readr::write_csv(runtime, file.path(out, "runtime.csv"))
  ci <- if ("bulk_input" %in% names(est)) unique(est$method[est$bulk_input == "cohort"]) else character()
  notes <- if (length(ci)) c("## Note: different bulk input", "",
    paste0(paste(ci, collapse = ", "), " standardises genes across bulk samples, so it was given the whole cohort ",
           "(every unit's samples of that bulk kind; for pseudo-bulk, one pseudo-bulk per unit) with the same held-out ",
           "reference, and only the held-out unit's estimates were kept. Every other method saw only the held-out unit's samples. ",
           "Its scores are therefore not a like-for-like comparison: it used the other units' bulk (not their cells) at fit time."), "")
} else if (t$type == "generative") {
  # score each tool's generated cells, and (compare_with) the sampling arms, on
  # the same genes: the tool's genes x the bundle's, top HVGs of the atlas
  b <- bundle_read(getarg("--bundle")); meta <- b$meta; X <- b$X; lv <- t$params$level
  cmp <- list.dirs(getarg("--compare", "compare"), recursive = FALSE)
  kind <- t$params$bulk_kind %||% names(b$bulk)[1]
  bsamp <- b$bulk_samples[b$bulk_samples$kind == kind, ]
  rows <- list(); pw_rows <- list(); nn_rows <- list()
  rz <- t$params$realism; gsets <- read_gene_sets(rz$gene_sets)
  for (d in ud) {
    u <- basename(d)
    atl <- meta$cell[outside_group(meta, u) & !is.na(meta[[lv]])]
    set.seed(1); sub <- if (length(atl) > 20000) sample(atl, 20000) else atl
    real <- meta$cell[meta$unit == u & !is.na(meta[[lv]])]
    if (length(real) > 3000) real <- sample(real, 3000)
    bulk_u <- rowMeans(b$bulk[[kind]][, bsamp$sample[bsamp$unit == u], drop = FALSE])
    halves <- split_real(real, seed = sum(utf8ToInt(u)))
    for (tool in basename(list.dirs(d, recursive = FALSE))) {
      f <- file.path(d, tool, "matrix.mtx.gz"); if (!file.exists(f)) next
      gm <- Matrix::t(as(Matrix::readMM(f), "CsparseMatrix"))
      rownames(gm) <- readLines(file.path(d, tool, "genes.txt"))
      obs <- readr::read_tsv(file.path(d, tool, "obs.tsv"), show_col_types = FALSE)
      G0 <- intersect(rownames(gm), rownames(X))
      G <- top_hvgs(X[G0, sub], t$params$hvgs_score %||% 500)
      lr <- as.matrix(lognorm(X[G, real])); sr <- meta[[lv]][match(real, meta$cell)]
      am <- Matrix::rowMeans(lognorm(X[G, sub]))
      ls <- as.matrix(lognorm(gm[G, , drop = FALSE]))
      # realism on all shared genes, against half of the real cells; samples cut to the other half's size
      R_rz <- X[G0, halves$ref]; hv_rz <- top_hvgs(R_rz, rz$hvgs); n_rz <- min(length(halves$ceiling), ncol(gm))
      wi <- isTRUE(rz$pathway_within)
      R_st <- if (wi) meta[[lv]][match(halves$ref, meta$cell)] else NULL
      rzm <- function(M, arm, seed, states = NULL) {
        r <- realism_metrics(M, R_rz, hv_rz, gsets, unlist(rz$ks), rz$npc, rz$quantile,
                             S_states = if (wi) states else NULL, R_states = R_st)
        if (nrow(r$pathways)) pw_rows[[length(pw_rows) + 1]] <<- dplyr::mutate(r$pathways, unit = u, genes = tool, arm = arm, seed = seed)
        nn_rows[[length(nn_rows) + 1]] <<- tibble::tibble(unit = u, genes = tool, arm = arm, seed = seed, ratio = signif(r$nn_ratio, 4))
        r$summary
      }
      gcols <- realism_subset(seq_len(ncol(gm)), n_rz)
      rows[[length(rows) + 1]] <- dplyr::mutate({ cc <- realism_subset(halves$ceiling, n_rz); rzm(X[G0, cc], "real_split", 1L, meta[[lv]][match(cc, meta$cell)]) },
                                                unit = u, level = lv, arm = "real_split", seed = 1L, genes = tool)
      rows[[length(rows) + 1]] <- dplyr::mutate(dplyr::bind_cols(cell_metrics(ls, obs$state, lr, sr, am, Matrix::rowSums(gm[G0, ]), bulk_u),
                                                                 rzm(gm[G0, gcols, drop = FALSE], tool, 1L, obs$state[gcols])),
                                                unit = u, level = lv, arm = tool, seed = 1, genes = tool)
      for (cd in cmp[basename(cmp) == u]) for (sf in list.files(file.path(cd, "samples"), full.names = TRUE)) {
        cells <- readLines(sf); arm <- sub("__.*$", "", basename(sf)); seed <- as.integer(sub("^.*__([0-9]+)\\.txt$", "\\1", basename(sf)))
        ls2 <- as.matrix(lognorm(X[G, cells]))
        rows[[length(rows) + 1]] <- dplyr::mutate(dplyr::bind_cols(cell_metrics(ls2, meta[[lv]][match(cells, meta$cell)], lr, sr, am,
                                                                                Matrix::rowSums(X[G0, cells]), bulk_u),
                                                                   { cc <- realism_subset(cells, n_rz, seed); rzm(X[G0, cc], arm, seed, meta[[lv]][match(cc, meta$cell)]) }),
                                                  unit = u, level = lv, arm = arm, seed = seed, genes = tool)
      }
    }
  }
  pw <- dplyr::bind_rows(pw_rows); nn <- dplyr::bind_rows(nn_rows); fcol <- "genes"
  sc <- dplyr::bind_rows(rows) |> dplyr::group_by(unit, level, genes, arm) |>
    dplyr::summarise(dplyr::across(dplyr::any_of(c(CELL_METRICS, REALISM_METRICS, REALISM_EXTRA)), ~ mean(.x, na.rm = TRUE)), n_seeds = dplyr::n(), .groups = "drop")
  groups <- c("level", "genes"); by <- "arm"
  base <- if (length(cmp) && "deconv_weighted" %in% sc$arm) "deconv_weighted" else unique(sc$arm)[1]
  metrics <- c(CELL_METRICS, REALISM_METRICS); lower <- c(CELL_LOWER, REALISM_LOWER)
} else {
  sc <- rd("metrics.csv")
  if (t$type == "sampling") {
    sc <- sc |> dplyr::group_by(unit, level, arm) |> dplyr::summarise(dplyr::across(comp_tvd:bulk_pearson, ~ mean(.x, na.rm = TRUE)), n_seeds = dplyr::n(), .groups = "drop")
    rzs <- rd("realism.csv")
    if (nrow(rzs)) {
      rzs <- rzs |> dplyr::group_by(unit, level, arm) |>
        dplyr::summarise(dplyr::across(dplyr::any_of(c(REALISM_METRICS, REALISM_EXTRA)), ~ mean(.x, na.rm = TRUE)), .groups = "drop")
      sc <- dplyr::full_join(sc, rzs, by = c("unit", "level", "arm"))
    }
    pw <- rd("realism_pathways.csv"); nn <- rd("realism_nn.csv.gz"); fcol <- NULL
    groups <- "level"; by <- "arm"; base <- "deconv"
  }
  metrics <- c(CELL_METRICS, REALISM_METRICS); lower <- c(CELL_LOWER, REALISM_LOWER)
}
readr::write_csv(sc, file.path(out, "scores.csv"))
med <- sc |> dplyr::group_by(dplyr::across(dplyr::all_of(c(groups, by)))) |>
  dplyr::summarise(dplyr::across(dplyr::any_of(metrics), ~ stats::median(.x, na.rm = TRUE)), n_units = dplyr::n(), .groups = "drop")
readr::write_csv(med, file.path(out, "medians.csv"))
ug <- unit_groups(readr::read_tsv(file.path(getarg("--bundle"), "meta.tsv"), show_col_types = FALSE, col_types = readr::cols(.default = "c")))
tests <- paired_tests(sc, by, base, groups, intersect(metrics, names(sc)), lower, cluster = ug)
if (t$type == "sampling" && "naive" %in% sc$arm) {   # also deconv vs naive
  tests <- dplyr::bind_rows(tests, paired_tests(dplyr::filter(sc, arm %in% c("naive", "deconv")), by, "naive", groups, intersect(metrics, names(sc)), lower, cluster = ug))
}
readr::write_csv(tests, file.path(out, "tests.csv"))

# realism: per gene set, the median over units (and seeds) of the relative covariance error
pw_med <- NULL
if (exists("pw") && !is.null(pw) && nrow(pw)) {
  pg <- intersect(c("genes", "arm"), names(pw))
  pw_med <- pw |> dplyr::group_by(dplyr::across(dplyr::all_of(c(pg, "gene_set")))) |>
    dplyr::summarise(n_genes = stats::median(n_genes), rel_cov = stats::median(rel_cov, na.rm = TRUE),
                     delta_cov = stats::median(delta_cov, na.rm = TRUE), n_units = dplyr::n_distinct(unit), .groups = "drop")
  readr::write_csv(pw_med, file.path(out, "realism_pathways.csv"))
}
# per-cell nearest-real distance / tau, for the Benchmark 5 figure
if (exists("nn") && !is.null(nn) && nrow(nn)) readr::write_csv(nn, file.path(out, "realism_nn.csv.gz"))
write_test_json(t, out, facet = if (exists("fcol")) fcol else NULL, base = base,
                seeds_averaged = t$type %in% c("sampling", "generative"),
                quantile = t$params$realism$quantile %||% NULL)

if (!exists("notes")) notes <- character()
writeLines(c(paste0("# ", t$id), "", paste0("Section: ", t$section %||% ""), paste0("Type: ", t$type, "; dataset: ", t$dataset),
             paste0("Units: ", length(unique(sc$unit)), "; independent groups in the paired tests: ", length(unique(ug[unique(sc$unit)]))), "", notes, "## Medians across units", "", md_table(med),
             "", paste0("## Paired tests against ", base, " (Wilcoxon, BH within this table)"), "", md_table(tests),
             if (!is.null(pw_med)) {
               hl <- unlist(t$params$realism$highlight)
               h <- if (length(hl)) dplyr::filter(pw_med, gene_set %in% hl) else pw_med
               c("", "## Pathway covariance (relative error, median over units)", "",
                 md_table(tidyr::pivot_wider(dplyr::select(h, dplyr::any_of(c("genes", "gene_set", "arm", "rel_cov"))),
                                             names_from = "arm", values_from = "rel_cov")))
             }),
           file.path(out, "summary.md"))
say("score: wrote ", nrow(sc), " unit rows, ", nrow(tests), " tests")
