# ---------------------------------------------------------------------------
# 44_realism.R -- realism and realizability of sampled or generated cells
#
# Every metric compares a sample S (sampled atlas cells or generated cells) with
# a reference half R of the held-out unit's real cells. The other half of the
# real cells is scored the same way as a ceiling (arm "real_split"), so each
# number has a real-versus-real reference.
#
#   Each sample and the ceiling half are cut at random to the smaller of the two sizes
#   before scoring, since neighbourhood overlap rises with the number of sample cells.
#
#   Shared space   50 PCs fitted on R (log-normalised HVGs, centred); S projected in.
#   knn_k<k>       neighbourhood overlap: for each real cell i, its k nearest other real
#                  cells N_real(i), and its k nearest sample cells, each replaced by that
#                  sample cell's nearest real cell (duplicates collapse) -> N_map(i);
#                  mean over i of |N_real(i) n N_map(i)| / k.
#   realizability  share of sample cells whose distance to the nearest real cell is within
#                  tau, the `quantile` (default 95th) percentile of real cells' own (leave-one-out) nearest-
#                  real-neighbour distance; nn_dist_ratio = median sample distance / median
#                  real leave-one-out distance (1 = as close as real cells are to each other).
#   sparsity_mae   mean over genes expressed in R of |P(x = 0 | S) - P(x = 0 | R)|;
#                  zero_frac_sample / zero_frac_real are the overall zero fractions.
#   pathway_cov    per gene set: ||Cov_R - Cov_S||_F (delta_cov) and that over ||Cov_R||_F
#                  (rel_cov), on log-normalised expression of the set's genes present
#                  (>= 5); pathway_cov_rel = median rel_cov over the sets scored. With
#                  state labels (pathway_within), covariance is computed within each state
#                  that has >= min_cells cells on both sides, and rel_cov per set is the
#                  mean over states weighted by the real cells in each (so composition,
#                  scored elsewhere, does not drive it: use this for multi-cell-type tissue).
# ---------------------------------------------------------------------------

#' Gene sets: every GMT file in cfg$file (name <tab> description <tab> genes...),
#' cut to cfg$sets when given, plus the built-in sets named in cfg$builtin.
#' Built-in: seurat_cc_2019 = Seurat's cc.genes.updated.2019, the S-phase and G2/M
#' lists of Tirosh et al. 2016 with updated symbols (TIROSH_S_PHASE, TIROSH_G2M).
read_gene_sets <- function(cfg) {
  gs <- list()
  for (f in unlist(cfg$file %||% character())) {
    if (!nzchar(f)) next
    if (!file.exists(f)) stop("gene_sets.file not found: ", f)
    x <- strsplit(readLines(f, warn = FALSE), "\t")
    gs <- c(gs, stats::setNames(lapply(x, function(r) unique(r[-(1:2)][nzchar(r[-(1:2)])])), vapply(x, `[`, "", 1)))
  }
  keep <- unlist(cfg$sets %||% character())
  if (length(keep)) {
    miss <- setdiff(keep, names(gs)); if (length(miss)) warning("gene sets not found in the GMT files: ", paste(miss, collapse = ", "))
    gs <- gs[intersect(keep, names(gs))]
  }
  for (b in unlist(cfg$builtin %||% character())) {
    if (b == "seurat_cc_2019") {
      cc <- Seurat::cc.genes.updated.2019
      gs <- c(gs, list(TIROSH_S_PHASE = cc$s.genes, TIROSH_G2M = cc$g2m.genes))
    } else stop("unknown built-in gene set: ", b)
  }
  gs
}

#' A sample's cells, randomly cut to n (all of them when it has n or fewer).
realism_subset <- function(cells, n, seed = 1) {
  if (length(cells) <= n) return(cells)
  set.seed(seed); sample(cells, n)
}

#' Split the held-out unit's real cells into a reference half and a ceiling half.
split_real <- function(real, seed = 1) {
  set.seed(seed); i <- sample(length(real))
  h <- floor(length(real) / 2)
  list(ref = real[i[seq_len(h)]], ceiling = real[i[(h + 1):length(real)]])
}

.zero_frac <- function(M) {   # per-gene share of exact zeros (genes x cells)
  if (methods::is(M, "sparseMatrix")) 1 - Matrix::rowSums(M != 0) / ncol(M) else rowMeans(M == 0)
}

#' Realism of sample S against real reference R.
#' @param S,R genes x cells matrices on the same genes (raw counts, or a tool's expression)
#' @param hv genes for the shared PCA (rows of S and R)
#' @param gene_sets named list of gene vectors (from read_gene_sets); may be empty
#' @return list(summary = one-row tibble, pathways = tibble per gene set)
realism_metrics <- function(S, R, hv, gene_sets = list(), ks = c(10, 15, 30), npc = 50, quantile = 0.95,
                            S_states = NULL, R_states = NULL, min_cells = 30) {
  stopifnot(identical(rownames(S), rownames(R)))
  LS <- lognorm(S); LR <- lognorm(R)
  hv <- intersect(hv, rownames(R))
  Rl <- t(as.matrix(LR[hv, , drop = FALSE])); Sl <- t(as.matrix(LS[hv, , drop = FALSE]))
  npc <- min(npc, ncol(Rl) - 1, nrow(Rl) - 1)
  pc <- irlba::prcomp_irlba(Rl, n = npc, center = TRUE, scale. = FALSE)
  Pr <- pc$x; Ps <- sweep(Sl, 2, pc$center) %*% pc$rotation
  kmax <- min(max(ks), nrow(Pr) - 1, nrow(Ps))
  rr <- RANN::nn2(Pr, Pr, k = kmax + 1)                 # first hit is the cell itself
  rs <- RANN::nn2(Ps, Pr, k = kmax)                     # sample neighbours of each real cell
  anchor <- RANN::nn2(Pr, Ps, k = 1)                    # each sample cell's nearest real cell
  knn <- vapply(ks[ks <= kmax], function(k) {
    mean(vapply(seq_len(nrow(Pr)), function(i) {
      length(intersect(rr$nn.idx[i, 2:(k + 1)], unique(anchor$nn.idx[rs$nn.idx[i, 1:k], 1]))) / k
    }, 0))
  }, 0)
  names(knn) <- paste0("knn_k", ks[ks <= kmax])
  d_real <- rr$nn.dists[, 2]; tau <- stats::quantile(d_real, quantile, names = FALSE)
  d_s <- anchor$nn.dists[, 1]
  expressed <- Matrix::rowSums(R != 0) > 0
  zs <- .zero_frac(S[expressed, , drop = FALSE]); zr <- .zero_frac(R[expressed, , drop = FALSE])
  covd <- function(g, si, ri) {
    cr <- stats::cov(t(as.matrix(LR[g, ri, drop = FALSE]))); cs <- stats::cov(t(as.matrix(LS[g, si, drop = FALSE])))
    cs[!is.finite(cs)] <- 0; cr[!is.finite(cr)] <- 0; nr <- norm(cr, "F")
    c(delta = norm(cr - cs, "F"), rel = if (nr > 0) norm(cr - cs, "F") / nr else NA_real_)
  }
  within <- !is.null(S_states) && !is.null(R_states)
  if (within) {
    tab <- table(R_states); st <- names(tab)[tab >= min_cells & names(tab) %in% names(which(table(S_states) >= min_cells))]
  }
  pw <- lapply(names(gene_sets), function(n) {
    g <- intersect(gene_sets[[n]], rownames(R))
    if (length(g) < 5) return(NULL)
    if (!within) {
      d <- covd(g, seq_len(ncol(S)), seq_len(ncol(R)))
      return(tibble::tibble(gene_set = n, n_genes = length(g), delta_cov = d[["delta"]], rel_cov = d[["rel"]], n_states = NA_integer_))
    }
    if (!length(st)) return(NULL)
    d <- vapply(st, function(k) covd(g, which(S_states == k), which(R_states == k)), c(delta = 0, rel = 0))
    w <- as.numeric(tab[st])
    tibble::tibble(gene_set = n, n_genes = length(g), delta_cov = stats::weighted.mean(d["delta", ], w, na.rm = TRUE),
                   rel_cov = stats::weighted.mean(d["rel", ], w, na.rm = TRUE), n_states = length(st))
  })
  pw <- dplyr::bind_rows(pw)
  list(
    summary = dplyr::bind_cols(tibble::as_tibble(as.list(knn)), tibble::tibble(
      realizability = mean(d_s <= tau), nn_dist_ratio = stats::median(d_s) / stats::median(d_real),
      sparsity_mae = mean(abs(zs - zr)), zero_frac_sample = mean(zs), zero_frac_real = mean(zr),
      pathway_cov_rel = if (nrow(pw)) stats::median(pw$rel_cov, na.rm = TRUE) else NA_real_,
      n_real_ref = ncol(R), n_sample = ncol(S))),
    pathways = pw,
    nn_ratio = d_s / tau   # each sample cell's nearest-real distance over tau (Benchmark 5 figure)
  )
}

REALISM_METRICS <- c("knn_k10", "knn_k15", "knn_k30", "realizability", "nn_dist_ratio", "sparsity_mae", "pathway_cov_rel")
REALISM_LOWER <- c("nn_dist_ratio", "sparsity_mae", "pathway_cov_rel")
REALISM_EXTRA <- c("zero_frac_sample", "zero_frac_real")   # reported, not tested


# ---------------------------------------------------------------------------
# Figures for Benchmark 4 (single-cell realism) and Benchmark 5 (biological
# realizability). sc: per-unit scores (one row per unit x arm [x genes]);
# pw: per-unit pathway table; nn: per-cell nearest-real distance / tau.
# ---------------------------------------------------------------------------
.arm_levels <- function(a) {
  lead <- intersect(c("real_split", "oracle", "deconv_weighted", "deconv", "naive"), a)
  c(lead, sort(setdiff(a, lead)))
}
.arm_label <- function(a) ifelse(a == "real_split", "real vs real\n(ceiling)", gsub("_", " ", a))

.strip_panel <- function(d, metric, label, facet_cols = NULL) {
  d <- d[is.finite(d[[metric]]), , drop = FALSE]
  if (!nrow(d)) return(NULL)
  # spread each arm's units evenly around its slot (rule: countable replicates)
  d <- d |> dplyr::group_by(dplyr::across(dplyr::all_of(c(facet_cols, "arm")))) |>
    dplyr::mutate(xo = as.numeric(arm) + if (dplyr::n() > 1) seq(-0.18, 0.18, length.out = dplyr::n())[rank(.data[[metric]], ties.method = "first")] else 0) |>
    dplyr::ungroup()
  med <- d |> dplyr::group_by(dplyr::across(dplyr::all_of(c(facet_cols, "arm")))) |>
    dplyr::summarise(m = stats::median(.data[[metric]]), .groups = "drop")
  g <- ggplot2::ggplot() +
    ggplot2::geom_segment(data = med, ggplot2::aes(x = as.numeric(arm) - 0.3, xend = as.numeric(arm) + 0.3, y = m, yend = m,
                                                   colour = arm == "real_split"), linewidth = 0.8) +
    ggplot2::geom_point(data = d, ggplot2::aes(xo, .data[[metric]], colour = arm == "real_split"), size = 1.3, alpha = 0.85) +
    ggplot2::scale_colour_manual(values = c(`FALSE` = "#3B3B3B", `TRUE` = "#8C8C8C"), guide = "none") +
    ggplot2::scale_x_continuous(breaks = seq_along(levels(d$arm)), labels = .arm_label(levels(d$arm)), expand = ggplot2::expansion(add = 0.5)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.06)) +
    ggplot2::labs(x = NULL, y = NULL, title = label) +
    ggplot2::theme_classic(base_size = 9) +
    ggplot2::theme(plot.title = ggplot2::element_text(size = 9, hjust = 0), axis.text = ggplot2::element_text(size = 7),
                   axis.text.x = ggplot2::element_text(angle = 35, hjust = 1), strip.background = ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(size = 8, hjust = 0), panel.grid.major.y = ggplot2::element_line(colour = "grey92", linewidth = 0.3))
  if (length(facet_cols)) g <- g + ggplot2::facet_wrap(stats::as.formula(paste("~", facet_cols)), nrow = 1)
  g
}

plot_benchmark45 <- function(sc, pw, nn, out, test_id, facet_cols = NULL) {
  if (!all(c("knn_k15", "realizability") %in% names(sc))) return(invisible(NULL))
  sc$arm <- factor(sc$arm, levels = .arm_levels(unique(sc$arm)))
  nu <- length(unique(sc$unit))
  cap <- paste0(test_id, ": n = ", nu, " held-out units; points = units (mean over seeds), bars = medians. ",
                "Ceiling = the unit's other half of real cells, scored the same way.")
  wrapc <- function(x) paste(strwrap(x, 130), collapse = "\n")
  cap <- wrapc(cap)
  b4 <- list(c("knn_k10", "Neighbourhood overlap,\nk = 10 (higher = better)"), c("knn_k15", "Neighbourhood overlap,\nk = 15 (higher = better)"),
             c("knn_k30", "Neighbourhood overlap,\nk = 30 (higher = better)"), c("sparsity_mae", "Zero-fraction error\n(lower = better)"),
             c("pathway_cov_rel", "Pathway covariance error, median\nover gene sets (lower = better)"))
  p4 <- Filter(Negate(is.null), lapply(b4, function(m) if (m[1] %in% names(sc)) .strip_panel(sc, m[1], m[2], facet_cols)))
  w <- if (length(facet_cols)) 7.2 else 7.2
  if (length(p4)) {
    nf <- if (length(facet_cols)) length(unique(sc[[facet_cols]])) else 1
    f4 <- patchwork::wrap_plots(p4, ncol = if (nf > 1) 1 else 3) +
      patchwork::plot_annotation(tag_levels = "a", caption = cap,
                                 theme = ggplot2::theme(plot.caption = ggplot2::element_text(size = 7, hjust = 0))) &
      ggplot2::theme(plot.tag = ggplot2::element_text(size = 10, face = "bold"))
    h <- if (nf > 1) 2.1 * length(p4) else 5.4
    ggplot2::ggsave(file.path(out, "figure_benchmark4.png"), f4, width = w, height = h, dpi = 300)
  }
  # pathway heatmap: median relative covariance error per gene set and arm
  if (!is.null(pw) && nrow(pw)) {
    gcol <- intersect(c("genes", "arm"), names(pw))
    hm <- pw |> dplyr::group_by(dplyr::across(dplyr::all_of(c(gcol, "gene_set")))) |>
      dplyr::summarise(rel = stats::median(rel_cov, na.rm = TRUE), .groups = "drop")
    hm$arm <- factor(hm$arm, levels = .arm_levels(unique(hm$arm)))
    ordr <- hm |> dplyr::filter(arm == "real_split") |> dplyr::group_by(gene_set) |> dplyr::summarise(r = stats::median(rel))
    hm$gene_set <- factor(hm$gene_set, levels = if (nrow(ordr)) ordr$gene_set[order(ordr$r)] else sort(unique(hm$gene_set)))
    gh <- ggplot2::ggplot(hm, ggplot2::aes(arm, gene_set, fill = rel)) + ggplot2::geom_tile(colour = "white") +
      ggplot2::geom_text(ggplot2::aes(label = formatC(rel, digits = 2, format = "f"), colour = rel > stats::median(rel)), size = 2.4) +
      ggplot2::scale_colour_manual(values = c(`TRUE` = "black", `FALSE` = "white"), guide = "none") +
      ggplot2::scale_fill_viridis_c(name = "Relative\ncovariance error\n(lower = better)", option = "viridis") +
      ggplot2::scale_x_discrete(labels = .arm_label) +
      ggplot2::labs(x = NULL, y = NULL, caption = paste0(test_id, ": median over ", nu, " held-out units; sets ordered by the ceiling's error")) +
      ggplot2::theme_minimal(base_size = 9) +
      ggplot2::theme(axis.text = ggplot2::element_text(size = 7), axis.text.x = ggplot2::element_text(angle = 35, hjust = 1),
                     panel.grid = ggplot2::element_blank(), plot.caption = ggplot2::element_text(size = 7, hjust = 0),
                     legend.title = ggplot2::element_text(size = 8), legend.text = ggplot2::element_text(size = 7))
    if ("genes" %in% names(hm)) gh <- gh + ggplot2::facet_wrap(~ genes, nrow = 1, scales = "free_x")
    ggplot2::ggsave(file.path(out, "figure_benchmark4_pathways.png"), gh,
                    width = 7.2, height = max(2.6, 1.3 + 0.3 * length(unique(hm$gene_set))), dpi = 300)
  }
  # Benchmark 5
  p5 <- list(.strip_panel(sc, "realizability", "Realizability: share of cells\nwithin tau (higher = better)", facet_cols),
             .strip_panel(sc, "nn_dist_ratio", "Nearest-real distance ratio\n(1 = as close as real cells are)", facet_cols))
  p5 <- Filter(Negate(is.null), p5)
  if (!is.null(nn) && nrow(nn)) {
    nn$arm <- factor(nn$arm, levels = .arm_levels(unique(nn$arm)))
    lt <- stats::setNames(rep(c("solid", "22", "42", "12", "4212", "1343"), length.out = nlevels(nn$arm)), levels(nn$arm))
    cl <- stats::setNames(c("#8C8C8C", "#1B9E77", "#D95F02", "#7570B3", "#E7298A", "#66A61E", "#E6AB02", "#A6761D")[seq_len(nlevels(nn$arm))], levels(nn$arm))
    ge <- ggplot2::ggplot(nn, ggplot2::aes(pmin(ratio, 4), colour = arm, linetype = arm)) +
      ggplot2::stat_ecdf(linewidth = 0.6) +
      ggplot2::geom_vline(xintercept = 1, colour = "grey40", linewidth = 0.4) +
      ggplot2::annotate("text", x = 1.04, y = 0.04, label = "tau", hjust = 0, size = 2.5, colour = "grey30") +
      ggplot2::scale_colour_manual(values = cl, labels = .arm_label, name = NULL) +
      ggplot2::scale_linetype_manual(values = lt, labels = .arm_label, name = NULL) +
      ggplot2::labs(x = "Distance to nearest real cell / tau (capped at 4)", y = "Share of cells",
                    title = "Distance of each cell to the nearest real cell") +
      ggplot2::theme_classic(base_size = 9) +
      ggplot2::theme(plot.title = ggplot2::element_text(size = 9, hjust = 0), axis.text = ggplot2::element_text(size = 7),
                     legend.text = ggplot2::element_text(size = 7), legend.key.width = ggplot2::unit(1.4, "lines"),
                     legend.position = "right", strip.background = ggplot2::element_blank(), strip.text = ggplot2::element_text(size = 8, hjust = 0))
    if (length(facet_cols) && facet_cols %in% names(nn)) ge <- ge + ggplot2::facet_wrap(stats::as.formula(paste("~", facet_cols)), nrow = 1)
    p5 <- c(p5, list(ge))
  }
  if (length(p5)) {
    nf5 <- if (length(facet_cols)) length(unique(sc[[facet_cols]])) else 1
    lay <- if (nf5 > 1) NULL else "AB\nCC"
    f5 <- (if (is.null(lay)) patchwork::wrap_plots(p5, ncol = 1) else patchwork::wrap_plots(p5, design = lay)) +
      patchwork::plot_annotation(tag_levels = "a", caption = paste0(cap, "\ntau = 95th percentile of the real cells' own nearest-real-neighbour distances."),
                                 theme = ggplot2::theme(plot.caption = ggplot2::element_text(size = 7, hjust = 0))) &
      ggplot2::theme(plot.tag = ggplot2::element_text(size = 10, face = "bold"))
    ggplot2::ggsave(file.path(out, "figure_benchmark5.png"), f5, width = 7.2, height = if (nf5 > 1) 2.4 * length(p5) else 5.8, dpi = 300)
  }
  invisible(NULL)
}
