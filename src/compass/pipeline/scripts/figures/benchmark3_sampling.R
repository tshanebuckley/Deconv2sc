#!/usr/bin/env Rscript
# benchmark3_sampling.R -- Benchmark 3: sampling and generation of single cells
#   Rscript benchmark3_sampling.R --test-dir <dir> [--out dir] [--format svg|png]
# Reads scores.csv (sampling / generative: one row per unit x arm [x genes], seeds
# averaged). Writes figure_benchmark3: one panel per cell metric, comparing each
# arm's cells with the held-out unit's real cells; generative tests facet by tool genes.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "_figures.R"))

sc <- fig_read(TEST_DIR, "scores.csv")
if (is.null(sc) || !nrow(sc)) stop("benchmark3: no scores.csv in ", TEST_DIR)
sc <- dplyr::filter(sc, arm != "real_split")     # the realism ceiling has no cell metrics
sc$arm <- factor(sc$arm, levels = fig_levels(unique(sc$arm)))
facet <- TEST$facet
if (length(facet) && (!facet %in% names(sc) || length(unique(sc[[facet]])) < 2)) facet <- NULL
metrics <- list(
  c("comp_tvd", "State composition error, TVD\n(lower = better)"),
  c("state_mean_r", "Per-state mean expression r\n(higher = better)"),
  c("cov_rel_err", "Gene covariance error\n(lower = better)"),
  c("lfc_r", "Fold change vs atlas r\n(higher = better)"),
  c("auc", "Separable from real cells, AUC\n(lower = better; 0.5 = not)"),
  c("bulk_pearson", "Pseudo-bulk vs bulk r\n(higher = better)"))
p <- lapply(metrics, function(m) if (m[1] %in% names(sc) && any(is.finite(sc[[m[1]]]))) fig_boxes(sc, m[1], m[2], facet = facet))
np <- length(Filter(Negate(is.null), p))
nt <- if (length(facet)) length(unique(sc[[facet]])) else 1
pc <- if (nt > 1) 2 else 3   # metrics per row
genes <- if ("genes" %in% names(sc)) paste0("Scored on each tool's genes (", paste(unique(sc$genes), collapse = ", "), "). ") else ""
fig_save(p, file.path(OUT_DIR, "figure_benchmark3"),
         title = if (TEST$type == "generative") "Generated cells compared with the held-out unit's real cells" else
           "Sampled cells compared with the held-out unit's real cells",
         subtitle = fig_wrap(fig_box_subtitle(length(unique(sc$unit)), "Each unit is the mean over seeds"), if (nt > 1) 200 else 125),
         caption = fig_wrap(paste0(TEST$id, " (", TEST$dataset, "). ", genes,
                                   "Arms: oracle = true proportions; deconv / deconv weighted = deconvolved proportions, without / with bulk weighting; naive = atlas proportions.")),
         ncol = pc, width = fig_width(pc * nt, nlevels(sc$arm), chars = if (nt > 1) 0 else 31), height = 3 * ceiling(np / pc) + 1.2, format = FORMAT)
