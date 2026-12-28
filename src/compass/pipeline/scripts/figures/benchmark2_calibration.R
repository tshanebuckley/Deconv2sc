#!/usr/bin/env Rscript
# benchmark2_calibration.R -- Benchmark 2: calibration and orthogonal truth
#   Rscript benchmark2_calibration.R --test-dir <tests/<id>> [--out dir]
# calibration: scores.csv has version = uncorrected / in_sample / rotated per unit;
#   the figure pairs each unit's uncorrected and rotated (leave-units-out) scores.
# known_truth: scores.csv has truth = the external table or single_cell per unit,
#   target and method; the figure shows per-unit R2 against each truth.
# Writes figure_benchmark2.png.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "_figures.R"))

sc <- fig_read(TEST_DIR, "scores.csv")
if (is.null(sc) || !nrow(sc)) stop("benchmark2: no scores.csv in ", TEST_DIR)
out <- file.path(OUT_DIR, "figure_benchmark2.png")

if (TEST$type == "calibration") {
  d <- dplyr::filter(sc, version != "in_sample")
  d$version <- factor(d$version, levels = c("uncorrected", "rotated"), labels = c("uncorrected", "rotated\ncorrection"))
  paired <- function(metric, label) {
    ggplot(d, aes(version, .data[[metric]], group = unit)) +
      geom_line(colour = "grey75", linewidth = 0.4) + geom_point(size = 1.3, colour = "#3B3B3B") +
      stat_summary(aes(group = 1), fun = stats::median, geom = "crossbar", width = 0.35, linewidth = 0.4, colour = "black") +
      labs(x = NULL, y = NULL, title = label) + fig_theme() +
      theme(panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3))
  }
  cap <- fig_wrap(paste0(TEST$id, ": n = ", length(unique(d$unit)), " held-out units; lines join each unit's scores, ",
                         "bars = medians. Rotated: factors fitted without the unit; truth = ", gsub("_", "-", TEST$truth %||% "single_cell"), "."))
  fig_save(list(paired("r2", "Per-unit R\u00b2 (higher = better)"), paired("rmse", "Per-unit RMSE (lower = better)")),
           out, cap, ncol = 2, width = 7.2, height = 3.4)
} else if (TEST$type == "known_truth") {
  sc$method <- factor(sc$method, levels = fig_levels(unique(sc$method), lead = "cellGeometry"))
  facet <- Filter(function(k) length(unique(sc[[k]])) > 1 || k == "truth", c("target", "truth"))
  nf <- nrow(dplyr::distinct(sc[facet]))
  p <- list(fig_strip(sc, "r2", "Per-unit R\u00b2 against each truth (higher = better)", x = "method", facet = facet, grey = character()))
  fig_save(p, out, fig_caption(TEST, sc, "Panels: the external truth table and single-cell proportions, both mapped to the external table's states."),
           width = 7.2, height = 1.6 + 2.4 * ceiling(nf / 4))
} else {
  stop("benchmark2: test type ", TEST$type, " has no Benchmark 2 figure")
}
