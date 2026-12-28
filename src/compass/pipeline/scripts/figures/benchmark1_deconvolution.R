#!/usr/bin/env Rscript
# benchmark1_deconvolution.R -- Benchmark 1: bulk deconvolution against held-out truth
#   Rscript benchmark1_deconvolution.R --test-dir <tests/<id>> [--out dir]
# Reads scores.csv (heldout_deconv: one row per unit x level x reference x target x
# method; a unit's value is the median over its reference draws).
# Writes figure_benchmark1.png: per-unit R2 and RMSE by method, one row of panels
# per bulk target (and level / reference when the test has more than one).
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "_figures.R"))

sc <- fig_read(TEST_DIR, "scores.csv")
if (is.null(sc) || !nrow(sc)) stop("benchmark1: no scores.csv in ", TEST_DIR)
sc$method <- factor(sc$method, levels = fig_levels(unique(sc$method), lead = "cellGeometry"))
facet <- Filter(function(k) k %in% names(sc) && length(unique(sc[[k]])) > 1, c("level", "reference", "target"))
nf <- if (length(facet)) nrow(dplyr::distinct(sc[facet])) else 1
p <- list(fig_strip(sc, "r2", "Per-unit R\u00b2 against single-cell truth (higher = better)", x = "method", facet = facet, grey = character()),
          fig_strip(sc, "rmse", "Per-unit RMSE (lower = better)", x = "method", facet = facet, grey = character()))
fig_save(p, file.path(OUT_DIR, "figure_benchmark1.png"), fig_caption(TEST, sc, "Each unit's value is the median over its reference draws; n.d. = not run for that target."),
         ncol = 1, width = 7.2, height = 2 + 2.3 * 2 * max(1, ceiling(nf / 4)))
