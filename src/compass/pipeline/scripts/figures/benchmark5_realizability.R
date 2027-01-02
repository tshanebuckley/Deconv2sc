#!/usr/bin/env Rscript
# benchmark5_realizability.R -- Benchmark 5: biological realizability
#   Rscript benchmark5_realizability.R --test-dir <dir> [--out dir] [--format svg|png]
# Reads scores.csv (realizability, nn_dist_ratio per unit x arm) and
# realism_nn.csv.gz (each sampled cell's distance to its nearest real cell / tau).
# tau = the realism.quantile (default 95th) percentile of the real reference half's
# own nearest-real-neighbour distances. Writes figure_benchmark5.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "_figures.R"))

sc <- fig_read(TEST_DIR, "scores.csv")
if (is.null(sc) || !"realizability" %in% names(sc)) stop("benchmark5: no realizability column in ", TEST_DIR, "/scores.csv")
sc$arm <- factor(sc$arm, levels = fig_levels(unique(sc$arm)))
facet <- TEST$facet
if (length(facet) && (!facet %in% names(sc) || length(unique(sc[[facet]])) < 2)) facet <- NULL
q <- TEST$quantile %||% 0.95
p5 <- list(fig_boxes(sc, "realizability", "Realizability, share within tau\n(higher = better)", facet = facet),
           fig_boxes(sc, "nn_dist_ratio", "Nearest-real distance ratio\n(1 = as close as real cells)", facet = facet))
nn <- fig_read(TEST_DIR, "realism_nn.csv.gz")
if (!is.null(nn) && nrow(nn)) {
  nn$arm <- factor(nn$arm, levels = fig_levels(unique(nn$arm)))
  lt <- stats::setNames(rep(c("solid", "22", "42", "12", "4212", "1343", "solid"), length.out = nlevels(nn$arm)), levels(nn$arm))
  ge <- ggplot(nn, aes(pmin(ratio, 4), colour = arm, linetype = arm)) +
    stat_ecdf(linewidth = 0.7) +
    geom_vline(xintercept = 1, colour = "grey30", linewidth = 0.4) +
    annotate("text", x = 1.03, y = 0.05, label = "tau", hjust = 0, size = 2.9, colour = "grey20") +
    scale_colour_manual(values = fig_colours(levels(nn$arm)), labels = fig_label) +
    scale_linetype_manual(values = lt, labels = fig_label) +
    labs(x = "distance to nearest real cell / tau (capped at 4)", y = "share of cells",
         title = "Distance of each cell to its nearest real cell") +
    fig_theme() + theme(legend.position = "right", legend.key.width = unit(1.6, "lines"),
                        panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.3))
  if (length(facet) && facet %in% names(nn)) ge <- ge + facet_wrap(stats::as.formula(paste("~", facet)), nrow = 1)
  p5 <- c(p5, list(ge))
}
np <- length(Filter(Negate(is.null), p5))
nt <- if (length(facet)) length(unique(sc[[facet]])) else 1
fig_save(p5, file.path(OUT_DIR, "figure_benchmark5"), title = "Biological realizability of sampled and generated cells",
         subtitle = fig_wrap(fig_box_subtitle(length(unique(sc$unit)), "Grey = real ceiling"), if (nt > 1) 200 else 95),
         caption = fig_wrap(paste0(TEST$id, " (", TEST$dataset, "). tau = ", round(100 * q), "th percentile of the real reference half's own ",
                                   "nearest-real-neighbour distances; a cell within tau is as close to a real cell as real cells are to each other.")),
         design = if (np < 3) NULL else "AB\nCC", ncol = 2,
         width = fig_width(2 * nt, nlevels(sc$arm)), height = if (np < 3) 4 else 7, format = FORMAT)
