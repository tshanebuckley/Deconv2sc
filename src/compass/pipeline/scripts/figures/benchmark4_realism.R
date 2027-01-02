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
nt <- if (length(facet)) length(unique(sc[[facet]])) else 1
pc <- if (nt > 1) 2 else 3   # metrics per row
cap <- fig_wrap(paste0(TEST$id, " (", TEST$dataset, "). Ceiling = the unit's other half of real cells, scored the same way. ",
                       "kNN overlap: share of each cell's k nearest neighbours (in a PCA of real cells) shared with its nearest real cell."))
b4 <- list(c("knn_k10", "kNN overlap, k = 10\n(higher = better)"), c("knn_k15", "kNN overlap, k = 15\n(higher = better)"),
           c("knn_k30", "kNN overlap, k = 30\n(higher = better)"), c("sparsity_mae", "Zero-fraction error\n(lower = better)"),
           c("pathway_cov_rel", "Pathway covariance error,\nmedian over gene sets (lower = better)"))
p4 <- lapply(b4, function(m) if (m[1] %in% names(sc)) fig_boxes(sc, m[1], m[2], facet = facet))
np <- length(Filter(Negate(is.null), p4))
fig_save(p4, file.path(OUT_DIR, "figure_benchmark4"), title = "Single-cell realism of sampled and generated cells",
         subtitle = fig_wrap(fig_box_subtitle(nu, "Grey = real ceiling"), if (nt > 1) 200 else 110), caption = cap,
         ncol = pc, width = fig_width(pc * nt, nlevels(sc$arm)), height = 3 * ceiling(np / pc) + 1.2, format = FORMAT)

# pathway heatmap: median relative covariance error per gene set and arm. More than
# MAX_SETS sets go to one figure per collection (the part of the name before the first _).
MAX_SETS <- 60
hm <- fig_read(TEST_DIR, "realism_pathways.csv")
if (!is.null(hm) && nrow(hm)) {
  hm$arm <- factor(hm$arm, levels = fig_levels(unique(hm$arm)))
  hm$collection <- sub("_.*$", "", hm$gene_set)
  nu2 <- max(hm$n_units, na.rm = TRUE)
  rng <- range(hm$rel_cov, na.rm = TRUE); mid <- stats::median(hm$rel_cov, na.rm = TRUE)   # one colour scale in every figure
  heat <- function(h, lv) {
    h <- dplyr::filter(h, gene_set %in% lv); h$gene_set <- factor(h$gene_set, levels = lv)
    g <- ggplot(h, aes(arm, gene_set, fill = rel_cov)) + geom_tile(colour = "white", linewidth = 0.6) +
      geom_text(aes(label = formatC(rel_cov, digits = 2, format = "f"), colour = rel_cov > mid), size = 2.9) +
      scale_colour_manual(values = c(`TRUE` = "black", `FALSE` = "white"), guide = "none") +
      scale_fill_viridis_c(name = "Relative covariance error\n(lower = better)", option = "viridis", limits = rng) +
      scale_x_discrete(labels = fig_label, expand = c(0, 0)) +
      scale_y_discrete(expand = c(0, 0), labels = function(x) gsub("_", " ", sub("^(HALLMARK|GREEN2024)_", "", x))) +
      labs(x = NULL, y = NULL) + fig_theme() +
      theme(axis.text.x = element_text(angle = 30, hjust = 1), panel.grid = element_blank(), legend.position = "right",
            legend.title = element_text(size = 8.5))
    if ("genes" %in% names(h)) g <- g + facet_wrap(~ genes, nrow = 1, scales = "free_x")
    g
  }
  draw_sets <- function(h, suffix = "") {
    o <- h |> dplyr::group_by(gene_set) |>
      dplyr::summarise(r = if (any(arm == "real_split")) stats::median(rel_cov[arm == "real_split"]) else stats::median(rel_cov))
    lv <- o$gene_set[order(o$r)]; n <- length(lv)
    cells <- nlevels(h$arm) * (if ("genes" %in% names(h)) length(unique(h$genes)) else 1)
    block <- 0.085 * max(nchar(sub("^(HALLMARK|GREEN2024)_", "", lv))) + 0.45 * cells + 0.3   # labels + tiles, inches
    k <- if (n > MAX_SETS && 2 * block + 1.7 <= 1.3 * FIG_MAX_WIDTH) 2 else 1                     # a long list in two columns
    rows <- ceiling(n / k)
    parts <- lapply(rev(seq_len(k)), function(j) lv[seq((j - 1) * rows + 1, min(n, j * rows))])  # lowest error at the bottom right
    fig_save(lapply(parts, function(l) heat(h, l)), file.path(OUT_DIR, paste0("figure_benchmark4_pathways", suffix)),
             title = paste0("Gene-set covariance error by arm", if (nzchar(suffix)) paste0(": ", h$collection[1], ", ", n, " sets")),
             subtitle = paste0("Median over ", nu2, " held-out unit", if (nu2 == 1) "" else "s", "; gene sets ordered by the ceiling's error"),
             caption = paste0(TEST$id, ". Relative error = ||cov(sample) - cov(real)||_F / ||cov(real)||_F on each set's genes."),
             ncol = k, guides = "collect", width = max(FIG_WIDTH, k * block + 1.7), height = max(3, 1.9 + 0.25 * rows), format = FORMAT)
  }
  if (length(unique(hm$gene_set)) > MAX_SETS) {
    for (co in unique(hm$collection)) draw_sets(dplyr::filter(hm, collection == co), paste0("_", tolower(co)))
  } else draw_sets(hm)
}
