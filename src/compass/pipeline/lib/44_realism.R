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
