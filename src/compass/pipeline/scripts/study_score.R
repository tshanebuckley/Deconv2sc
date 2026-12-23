#!/usr/bin/env Rscript
# study_score.R -- collect a unit-level test's outputs, score them, test them
#   Rscript study_score.R --params params.json --bundle bundle --units dir --out dir
# heldout_deconv: per-unit R2 / RMSE / r for every level x reference x target x
#   method; medians; paired Wilcoxon of each method against cellGeometry.
# sampling, generative: per-unit cell metrics (written by the unit step);
#   medians; paired Wilcoxon against the test's base arm.
# Writes scores.csv (one row per unit and setting), medians.csv, tests.csv,
# summary.md and figure.png.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "_bootstrap.R"))
lib_source(c("40_study_io.R", "42_study_score.R"))
suppressPackageStartupMessages(library(ggplot2))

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
  sc <- sd |> dplyr::group_by(unit, level, reference, target, method) |>
    dplyr::summarise(r2_min = min(r2), r2_max = max(r2), n_draws = dplyr::n(),
                     dplyr::across(c(r2, rmse, r), stats::median), n_samples = n_samples[1], .groups = "drop")
  groups <- c("level", "reference", "target"); by <- "method"; base <- "cellGeometry"
  metrics <- c("r2", "rmse", "r"); lower <- "rmse"
  runtime <- est |> dplyr::distinct(unit, level, reference, target, method, seconds) |>
    dplyr::group_by(method) |> dplyr::summarise(median_seconds = stats::median(seconds, na.rm = TRUE))
  readr::write_csv(runtime, file.path(out, "runtime.csv"))
  fig_y <- "r2"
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
  rows <- list()
  for (d in ud) {
    u <- basename(d)
    atl <- meta$cell[meta$unit != u & !is.na(meta[[lv]])]
    set.seed(1); sub <- if (length(atl) > 20000) sample(atl, 20000) else atl
    real <- meta$cell[meta$unit == u & !is.na(meta[[lv]])]
    if (length(real) > 3000) real <- sample(real, 3000)
    bulk_u <- rowMeans(b$bulk[[kind]][, bsamp$sample[bsamp$unit == u], drop = FALSE])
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
      rows[[length(rows) + 1]] <- dplyr::mutate(cell_metrics(ls, obs$state, lr, sr, am, Matrix::rowSums(gm[G0, ]), bulk_u),
                                                unit = u, level = lv, arm = tool, seed = 1, genes = tool)
      for (cd in cmp[basename(cmp) == u]) for (sf in list.files(file.path(cd, "samples"), full.names = TRUE)) {
        cells <- readLines(sf); arm <- sub("__.*$", "", basename(sf)); seed <- as.integer(sub("^.*__([0-9]+)\\.txt$", "\\1", basename(sf)))
        ls2 <- as.matrix(lognorm(X[G, cells]))
        rows[[length(rows) + 1]] <- dplyr::mutate(cell_metrics(ls2, meta[[lv]][match(cells, meta$cell)], lr, sr, am,
                                                               Matrix::rowSums(X[G0, cells]), bulk_u),
                                                  unit = u, level = lv, arm = arm, seed = seed, genes = tool)
      }
    }
  }
  sc <- dplyr::bind_rows(rows) |> dplyr::group_by(unit, level, genes, arm) |>
    dplyr::summarise(dplyr::across(comp_tvd:bulk_pearson, ~ mean(.x, na.rm = TRUE)), n_seeds = dplyr::n(), .groups = "drop")
  groups <- c("level", "genes"); by <- "arm"
  base <- if (length(cmp) && "deconv_weighted" %in% sc$arm) "deconv_weighted" else unique(sc$arm)[1]
  metrics <- c("comp_tvd", "state_mean_r", "cov_rel_err", "lfc_r", "auc", "bulk_pearson")
  lower <- c("comp_tvd", "cov_rel_err", "auc")
  fig_y <- "lfc_r"
} else {
  sc <- rd("metrics.csv")
  if (t$type == "sampling") {
    sc <- sc |> dplyr::group_by(unit, level, arm) |> dplyr::summarise(dplyr::across(comp_tvd:bulk_pearson, ~ mean(.x, na.rm = TRUE)), n_seeds = dplyr::n(), .groups = "drop")
    groups <- "level"; by <- "arm"; base <- "deconv"
  }
  metrics <- c("comp_tvd", "state_mean_r", "cov_rel_err", "lfc_r", "auc", "bulk_pearson")
  lower <- c("comp_tvd", "cov_rel_err", "auc")
  fig_y <- "lfc_r"
}
readr::write_csv(sc, file.path(out, "scores.csv"))
med <- sc |> dplyr::group_by(dplyr::across(dplyr::all_of(c(groups, by)))) |>
  dplyr::summarise(dplyr::across(dplyr::any_of(metrics), ~ stats::median(.x, na.rm = TRUE)), n_units = dplyr::n(), .groups = "drop")
readr::write_csv(med, file.path(out, "medians.csv"))
tests <- paired_tests(sc, by, base, groups, intersect(metrics, names(sc)), lower)
if (t$type == "sampling" && "naive" %in% sc$arm) {   # also deconv vs naive
  tests <- dplyr::bind_rows(tests, paired_tests(dplyr::filter(sc, arm %in% c("naive", "deconv")), by, "naive", groups, intersect(metrics, names(sc)), lower))
}
readr::write_csv(tests, file.path(out, "tests.csv"))

# figure: per-unit values of the headline metric by arm/method
g <- ggplot(sc, aes(.data[[by]], .data[[fig_y]])) +
  geom_boxplot(outlier.shape = NA, colour = "grey50") +
  geom_point(aes(colour = unit), position = position_jitter(width = 0.15, height = 0, seed = 1), size = 1.4) +
  facet_wrap(stats::as.formula(paste("~", paste(groups, collapse = " + "))), scales = "free_y") +
  labs(x = NULL, y = fig_y, title = paste0(t$id, ": ", fig_y, " per held-out unit"), colour = "unit") +
  theme_bw(base_size = 9) + theme(axis.text.x = element_text(angle = 40, hjust = 1))
ggsave(file.path(out, "figure.png"), g, width = 10, height = 6, dpi = 200)

if (!exists("notes")) notes <- character()
writeLines(c(paste0("# ", t$id), "", paste0("Section: ", t$section %||% ""), paste0("Type: ", t$type, "; dataset: ", t$dataset),
             paste0("Units: ", length(unique(sc$unit))), "", notes, "## Medians across units", "", md_table(med),
             "", paste0("## Paired tests against ", base, " (Wilcoxon, BH within this table)"), "", md_table(tests)),
           file.path(out, "summary.md"))
say("score: wrote ", nrow(sc), " unit rows, ", nrow(tests), " tests")
