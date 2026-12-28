#!/usr/bin/env Rscript
# benchmark4_realism.R -- Benchmark 4: single-cell realism
#   Rscript benchmark4_realism.R --test-dir <dir> [--out dir] [--format svg|png]
# Reads scores.csv (realism columns; arm real_split = the unit's other half of real
# cells, the ceiling) and realism_pathways.csv (median relative covariance error
# per gene set x arm [x genes]).
# Writes figure_benchmark4 (kNN overlap at k = 10/15/30, zero-fraction error,
# pathway covariance error) and figure_benchmark4_pathways (heatmap).
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "_figures.R"))

sc <- fig_read(TEST_DIR, "scores.csv")
if (is.null(sc) || !"knn_k15" %in% names(sc)) stop("benchmark4: no realism columns in ", TEST_DIR, "/scores.csv")
sc$arm <- factor(sc$arm, levels = fig_levels(unique(sc$arm)))
facet <- TEST$facet
if (length(facet) && (!facet %in% names(sc) || length(unique(sc[[facet]])) < 2)) facet <- NULL
nu <- length(unique(sc$unit))
cap <- fig_wrap(paste0(TEST$id, " (", TEST$dataset, "). Ceiling = the unit's other half of real cells, scored the same way. ",
                       "kNN overlap: share of each cell's k nearest neighbours (in a PCA of real cells) shared with its nearest real cell."))
b4 <- list(c("knn_k10", "kNN overlap, k = 10\n(higher = better)"), c("knn_k15", "kNN overlap, k = 15\n(higher = better)"),
           c("knn_k30", "kNN overlap, k = 30\n(higher = better)"), c("sparsity_mae", "Zero-fraction error\n(lower = better)"),
           c("pathway_cov_rel", "Pathway covariance error,\nmedian over gene sets (lower = better)"))
p4 <- lapply(b4, function(m) if (m[1] %in% names(sc)) fig_bars(sc, m[1], m[2], facet = facet))
np <- length(Filter(Negate(is.null), p4))
fig_save(p4, file.path(OUT_DIR, "figure_benchmark4"), title = "Single-cell realism of sampled and generated cells",
         subtitle = fig_bar_subtitle(nu, "grey = real ceiling"), caption = cap,
         ncol = if (length(facet)) 1 else 3, height = if (length(facet)) 2.3 * np + 1 else 7, format = FORMAT)

# pathway heatmap: median relative covariance error per gene set and arm
hm <- fig_read(TEST_DIR, "realism_pathways.csv")
if (!is.null(hm) && nrow(hm)) {
  hm$arm <- factor(hm$arm, levels = fig_levels(unique(hm$arm)))
  ordr <- hm |> dplyr::filter(arm == "real_split") |> dplyr::group_by(gene_set) |> dplyr::summarise(r = stats::median(rel_cov))
  hm$gene_set <- factor(hm$gene_set, levels = if (nrow(ordr)) ordr$gene_set[order(ordr$r)] else sort(unique(hm$gene_set)))
  nu2 <- max(hm$n_units, na.rm = TRUE)
  gh <- ggplot(hm, aes(arm, gene_set, fill = rel_cov)) + geom_tile(colour = "white", linewidth = 0.6) +
    geom_text(aes(label = formatC(rel_cov, digits = 2, format = "f"), colour = rel_cov > stats::median(rel_cov)), size = 2.9) +
    scale_colour_manual(values = c(`TRUE` = "black", `FALSE` = "white"), guide = "none") +
    scale_fill_viridis_c(name = "Relative covariance error\n(lower = better)", option = "viridis") +
    scale_x_discrete(labels = fig_label, expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
    labs(x = NULL, y = NULL) + fig_theme() +
    theme(axis.text.x = element_text(angle = 30, hjust = 1), panel.grid = element_blank(), legend.position = "right",
          legend.title = element_text(size = 8.5))
  if ("genes" %in% names(hm)) gh <- gh + facet_wrap(~ genes, nrow = 1, scales = "free_x")
  fig_save(list(gh), file.path(OUT_DIR, "figure_benchmark4_pathways"), title = "Gene-set covariance error by arm",
           subtitle = paste0("Median over ", nu2, " held-out unit", if (nu2 == 1) "" else "s", "; gene sets ordered by the ceiling's error"),
           caption = paste0(TEST$id, ". Relative error = ||cov(sample) - cov(real)||_F / ||cov(real)||_F on each set's genes."),
           height = max(3, 1.9 + 0.32 * nlevels(hm$gene_set)), format = FORMAT)
}
