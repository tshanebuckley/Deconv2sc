#!/usr/bin/env Rscript
# benchmark3_sampling.R -- Benchmark 3: sampling and generation of single cells
#   Rscript benchmark3_sampling.R --test-dir <tests/<id>> [--out dir]
# Reads scores.csv (sampling / generative: one row per unit x arm [x genes], seeds
# averaged). Writes figure_benchmark3.png: one panel per cell metric (composition,
# state means, covariance, bulk-contrast fold changes, separability, pseudo-bulk vs
# bulk), per-unit points with median bars; generative tests facet by tool genes.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "_figures.R"))

sc <- fig_read(TEST_DIR, "scores.csv")
if (is.null(sc) || !nrow(sc)) stop("benchmark3: no scores.csv in ", TEST_DIR)
sc <- dplyr::filter(sc, arm != "real_split")     # the realism ceiling has no cell metrics
sc$arm <- factor(sc$arm, levels = fig_levels(unique(sc$arm)))
facet <- TEST$facet
if (length(facet) && !facet %in% names(sc)) facet <- NULL
metrics <- list(
  c("comp_tvd", "State composition error, TVD\n(lower = better)"),
  c("state_mean_r", "Per-state mean expression r\n(higher = better)"),
  c("cov_rel_err", "Gene covariance error\n(lower = better)"),
  c("lfc_r", "Fold change vs atlas r\n(higher = better)"),
  c("auc", "Separable from real cells,\nAUC (lower = better; 0.5 = not)"),
  c("bulk_pearson", "Pseudo-bulk vs bulk r\n(higher = better)"))
p <- lapply(metrics, function(m) if (m[1] %in% names(sc) && any(is.finite(sc[[m[1]]]))) fig_strip(sc, m[1], m[2], facet = facet))
nf <- if (length(facet)) length(unique(sc[[facet]])) else 1
np <- length(Filter(Negate(is.null), p))
fig_save(p, file.path(OUT_DIR, "figure_benchmark3.png"), fig_caption(TEST, sc, "Each metric compares the arm's cells with the unit's real cells."),
         ncol = if (nf > 1) 1 else 3, height = if (nf > 1) 2.1 * np else 2.7 * ceiling(np / 3) + 0.4)
