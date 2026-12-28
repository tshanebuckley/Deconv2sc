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
#                  (>= 5); pathway_cov_rel = median rel_cov over the sets scored.
# ---------------------------------------------------------------------------

#' Gene sets from a GMT file (name <tab> description <tab> genes...), optionally only `sets`.
read_gene_sets <- function(cfg) {
  f <- cfg$file %||% NULL
  if (is.null(f) || !nzchar(f)) return(list())
  if (!file.exists(f)) stop("gene_sets.file not found: ", f)
  x <- strsplit(readLines(f, warn = FALSE), "\t")
  gs <- stats::setNames(lapply(x, function(r) unique(r[-(1:2)][nzchar(r[-(1:2)])])), vapply(x, `[`, "", 1))
  keep <- unlist(cfg$sets %||% character())
  if (length(keep)) {
    miss <- setdiff(keep, names(gs)); if (length(miss)) warning("gene sets not in ", f, ": ", paste(miss, collapse = ", "))
    gs <- gs[intersect(keep, names(gs))]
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
realism_metrics <- function(S, R, hv, gene_sets = list(), ks = c(10, 15, 30), npc = 50, quantile = 0.95) {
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
  pw <- lapply(names(gene_sets), function(n) {
    g <- intersect(gene_sets[[n]], rownames(R))
    if (length(g) < 5) return(NULL)
    cr <- stats::cov(t(as.matrix(LR[g, , drop = FALSE]))); cs <- stats::cov(t(as.matrix(LS[g, , drop = FALSE])))
    cs[!is.finite(cs)] <- 0; nr <- norm(cr, "F")
    tibble::tibble(gene_set = n, n_genes = length(g), delta_cov = norm(cr - cs, "F"), rel_cov = if (nr > 0) norm(cr - cs, "F") / nr else NA_real_)
  })
  pw <- dplyr::bind_rows(pw)
  list(
    summary = dplyr::bind_cols(tibble::as_tibble(as.list(knn)), tibble::tibble(
      realizability = mean(d_s <= tau), nn_dist_ratio = stats::median(d_s) / stats::median(d_real),
      sparsity_mae = mean(abs(zs - zr)), zero_frac_sample = mean(zs), zero_frac_real = mean(zr),
      pathway_cov_rel = if (nrow(pw)) stats::median(pw$rel_cov, na.rm = TRUE) else NA_real_,
      n_real_ref = ncol(R), n_sample = ncol(S))),
    pathways = pw
  )
}

REALISM_METRICS <- c("knn_k10", "knn_k15", "knn_k30", "realizability", "nn_dist_ratio", "sparsity_mae", "pathway_cov_rel")
REALISM_LOWER <- c("nn_dist_ratio", "sparsity_mae", "pathway_cov_rel")
REALISM_EXTRA <- c("zero_frac_sample", "zero_frac_real")   # reported, not tested
