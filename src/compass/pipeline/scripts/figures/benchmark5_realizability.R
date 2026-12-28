#!/usr/bin/env Rscript
# benchmark5_realizability.R -- Benchmark 5: biological realizability
#   Rscript benchmark5_realizability.R --test-dir <tests/<id>> [--out dir]
# Reads scores.csv (realizability, nn_dist_ratio per unit x arm) and
# realism_nn.csv.gz (each sampled cell's distance to its nearest real cell / tau).
# tau = the 95th percentile (realism.quantile) of the real reference half's own
# nearest-real-neighbour distances. Writes figure_benchmark5.png.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "_figures.R"))

sc <- fig_read(TEST_DIR, "scores.csv")
if (is.null(sc) || !"realizability" %in% names(sc)) stop("benchmark5: no realizability column in ", TEST_DIR, "/scores.csv")
sc$arm <- factor(sc$arm, levels = fig_levels(unique(sc$arm)))
facet <- TEST$facet
if (length(facet) && !facet %in% names(sc)) facet <- NULL
nf <- if (length(facet)) length(unique(sc[[facet]])) else 1
q <- TEST$quantile %||% 0.95

p5 <- list(fig_strip(sc, "realizability", "Realizability: share of cells\nwithin tau (higher = better)", facet = facet),
           fig_strip(sc, "nn_dist_ratio", "Nearest-real distance ratio\n(1 = as close as real cells are)", facet = facet))
nn <- fig_read(TEST_DIR, "realism_nn.csv.gz")
if (!is.null(nn) && nrow(nn)) {
  nn$arm <- factor(nn$arm, levels = fig_levels(unique(nn$arm)))
  lt <- stats::setNames(rep(c("solid", "22", "42", "12", "4212", "1343"), length.out = nlevels(nn$arm)), levels(nn$arm))
  cl <- stats::setNames(rep(c("#8C8C8C", "#1B9E77", "#D95F02", "#7570B3", "#E7298A", "#66A61E", "#E6AB02", "#A6761D"),
                            length.out = nlevels(nn$arm)), levels(nn$arm))
  ge <- ggplot(nn, aes(pmin(ratio, 4), colour = arm, linetype = arm)) +
    stat_ecdf(linewidth = 0.6) +
    geom_vline(xintercept = 1, colour = "grey40", linewidth = 0.4) +
    annotate("text", x = 1.04, y = 0.04, label = "tau", hjust = 0, size = 2.5, colour = "grey30") +
    scale_colour_manual(values = cl, labels = fig_label, name = NULL) +
    scale_linetype_manual(values = lt, labels = fig_label, name = NULL) +
    labs(x = "Distance to nearest real cell / tau (capped at 4)", y = "Share of cells",
         title = "Distance of each cell to the nearest real cell") +
    fig_theme() + theme(legend.key.width = unit(1.4, "lines"), legend.position = "right")
  if (length(facet) && facet %in% names(nn)) ge <- ge + facet_wrap(stats::as.formula(paste("~", facet)), nrow = 1)
  p5 <- c(p5, list(ge))
}
np <- length(Filter(Negate(is.null), p5))
cap <- paste0(fig_caption(TEST, sc, "Ceiling = the unit's other half of real cells, scored the same way."),
              "\ntau = ", round(100 * q), "th percentile of the real cells' own nearest-real-neighbour distances.")
fig_save(p5, file.path(OUT_DIR, "figure_benchmark5.png"), cap,
         design = if (nf > 1 || np < 3) NULL else "AB\nCC", ncol = if (nf > 1) 1 else NULL,
         height = if (nf > 1) 2.4 * np else 5.8)
