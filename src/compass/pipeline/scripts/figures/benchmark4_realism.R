#!/usr/bin/env Rscript
# benchmark4_realism.R -- Benchmark 4: single-cell realism
#   Rscript benchmark4_realism.R --test-dir <tests/<id>> [--out dir]
# Reads scores.csv (realism columns; arm real_split = the unit's other half of real
# cells, the ceiling) and realism_pathways.csv (median relative covariance error
# per gene set x arm [x genes]).
# Writes figure_benchmark4.png (kNN overlap at k = 10/15/30, zero-fraction error,
# pathway covariance error) and figure_benchmark4_pathways.png (heatmap).
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "_figures.R"))

sc <- fig_read(TEST_DIR, "scores.csv")
if (is.null(sc) || !"knn_k15" %in% names(sc)) stop("benchmark4: no realism columns in ", TEST_DIR, "/scores.csv")
sc$arm <- factor(sc$arm, levels = fig_levels(unique(sc$arm)))
facet <- TEST$facet
if (length(facet) && !facet %in% names(sc)) facet <- NULL
nf <- if (length(facet)) length(unique(sc[[facet]])) else 1
cap <- fig_caption(TEST, sc, "Ceiling = the unit's other half of real cells, scored the same way.")

b4 <- list(c("knn_k10", "Neighbourhood overlap,\nk = 10 (higher = better)"), c("knn_k15", "Neighbourhood overlap,\nk = 15 (higher = better)"),
           c("knn_k30", "Neighbourhood overlap,\nk = 30 (higher = better)"), c("sparsity_mae", "Zero-fraction error\n(lower = better)"),
           c("pathway_cov_rel", "Pathway covariance error, median\nover gene sets (lower = better)"))
p4 <- lapply(b4, function(m) if (m[1] %in% names(sc)) fig_strip(sc, m[1], m[2], facet = facet))
np <- length(Filter(Negate(is.null), p4))
fig_save(p4, file.path(OUT_DIR, "figure_benchmark4.png"), cap, ncol = if (nf > 1) 1 else 3,
         height = if (nf > 1) 2.1 * np else 5.4)

# pathway heatmap: median relative covariance error per gene set and arm
hm <- fig_read(TEST_DIR, "realism_pathways.csv")
if (!is.null(hm) && nrow(hm)) {
  hm$arm <- factor(hm$arm, levels = fig_levels(unique(hm$arm)))
  ordr <- hm |> dplyr::filter(arm == "real_split") |> dplyr::group_by(gene_set) |> dplyr::summarise(r = stats::median(rel_cov))
  hm$gene_set <- factor(hm$gene_set, levels = if (nrow(ordr)) ordr$gene_set[order(ordr$r)] else sort(unique(hm$gene_set)))
  nu <- max(hm$n_units, na.rm = TRUE)
  gh <- ggplot(hm, aes(arm, gene_set, fill = rel_cov)) + geom_tile(colour = "white") +
    geom_text(aes(label = formatC(rel_cov, digits = 2, format = "f"), colour = rel_cov > stats::median(rel_cov)), size = 2.4) +
    scale_colour_manual(values = c(`TRUE` = "black", `FALSE` = "white"), guide = "none") +
    scale_fill_viridis_c(name = "Relative\ncovariance error\n(lower = better)", option = "viridis") +
    scale_x_discrete(labels = fig_label) +
    labs(x = NULL, y = NULL, caption = paste0(TEST$id, ": median over ", nu, " held-out units; sets ordered by the ceiling's error")) +
    theme_minimal(base_size = 9) +
    theme(axis.text = element_text(size = 7), axis.text.x = element_text(angle = 35, hjust = 1),
          panel.grid = element_blank(), plot.caption = element_text(size = 7, hjust = 0),
          legend.title = element_text(size = 8), legend.text = element_text(size = 7))
  if ("genes" %in% names(hm)) gh <- gh + facet_wrap(~ genes, nrow = 1, scales = "free_x")
  f <- file.path(OUT_DIR, "figure_benchmark4_pathways.png")
  ggsave(f, gh, width = 7.2, height = max(2.6, 1.3 + 0.3 * length(unique(hm$gene_set))), dpi = 300)
  say("figure -> ", f)
}
