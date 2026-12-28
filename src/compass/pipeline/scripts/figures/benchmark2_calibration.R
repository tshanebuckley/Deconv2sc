#!/usr/bin/env Rscript
# benchmark2_calibration.R -- Benchmark 2: calibration and orthogonal truth
#   Rscript benchmark2_calibration.R --test-dir <dir> [--out dir] [--format svg|png]
# calibration: scores.csv (version = uncorrected / in_sample / rotated, per unit) and
#   factors.csv (per-state correction factor fitted on every unit). Rotated = the
#   unit's own factors fitted without it, the honest version.
# known_truth: scores.csv (truth = the external table or single_cell, per unit,
#   target and method).
# Writes figure_benchmark2.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "_figures.R"))

sc <- fig_read(TEST_DIR, "scores.csv")
if (is.null(sc) || !nrow(sc)) stop("benchmark2: no scores.csv in ", TEST_DIR)
out <- file.path(OUT_DIR, "figure_benchmark2")
sc$rmse_pp <- 100 * sc$rmse
nu <- length(unique(sc$unit))

if (TEST$type == "calibration") {
  sc$version <- factor(sc$version, levels = intersect(c("uncorrected", "in_sample", "rotated"), unique(sc$version)))
  truth <- gsub("_", "-", TEST$truth %||% "single_cell")
  p <- list(fig_bars(sc, "r2", "R\u00b2 (higher = better)", x = "version", lines = TRUE),
            fig_bars(sc, "rmse_pp", "RMSE, percentage points (lower = better)", x = "version", lines = TRUE))
  fa <- fig_read(TEST_DIR, "factors.csv")
  if (!is.null(fa) && nrow(fa)) {
    fa <- dplyr::filter(fa, is.finite(factor), factor > 0) |> dplyr::arrange(factor)
    fa$state <- factor(fa$state, levels = fa$state)
    p <- c(p, list(ggplot(fa, aes(factor, state)) +
      geom_vline(xintercept = 1, colour = "grey40", linewidth = 0.3) +
      geom_segment(aes(x = 1, xend = factor, yend = state), colour = FIG_COLOURS[["rotated"]], linewidth = 0.6) +
      geom_point(colour = FIG_COLOURS[["rotated"]], size = 2) +
      geom_text(aes(label = paste0("\u00d7", fig_num(factor)), hjust = ifelse(factor >= 1, -0.3, 1.3)), size = 2.7) +
      scale_x_log10(expand = expansion(mult = 0.2)) +
      labs(x = "correction factor (mean truth / mean estimate; log scale)", y = NULL,
           title = "Per-state correction factor, fitted on every unit") + fig_theme() +
      theme(panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.3))))
  }
  fig_save(p, out, title = paste0("Calibration of ", TEST$method %||% "the estimates", " against ", truth, " truth"),
           subtitle = fig_bar_subtitle(nu, "grey lines join each unit's scores"),
           caption = fig_wrap(paste0(TEST$id, " (", TEST$dataset, ", ", TEST$level %||% "", "). Uncorrected = the method's estimates; ",
                                     "in-sample = factors fitted on every unit, the unit included; rotated = factors fitted without the unit.")),
           design = if (length(p) == 3) "AB\nCC" else NULL, ncol = 2,
           height = if (length(p) == 3) 3.4 + 0.28 * nlevels(fa$state) + 0.9 else 3.6, format = FORMAT)
} else if (TEST$type == "known_truth") {
  sc$method <- factor(sc$method, levels = fig_levels(unique(sc$method), lead = "cellGeometry"))
  sc$truth <- gsub("_", "-", sc$truth)
  facet <- c(Filter(function(k) length(unique(sc[[k]])) > 1, "target"), "truth")
  fig_save(list(fig_bars(sc, "r2", "R\u00b2 (higher = better)", x = "method", facet = facet),
                fig_bars(sc, "rmse_pp", "RMSE, percentage points (lower = better)", x = "method", facet = facet)),
           out, title = paste0("Deconvolution scored against ", gsub("_", "-", TEST$truth), " and single-cell truth"),
           subtitle = fig_bar_subtitle(nu, "both truths mapped to the external table's states"),
           caption = paste0(TEST$id, " (", TEST$dataset, ")."), ncol = 1, height = 6.2, format = FORMAT)
} else {
  stop("benchmark2: test type ", TEST$type, " has no Benchmark 2 figure")
}
