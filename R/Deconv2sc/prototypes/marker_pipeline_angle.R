# ---------------------------------------------------------------------------
# marker_pipeline_angle.R -- PROTOTYPE alternative to marker_pipeline()
#
# marker_pipeline() trims every gene co-expressed in another cell type (score =
# second-highest / highest log mean, cut by Otsu) and then drops cell types left
# with no or weakly expressed markers. On merged CD4+CD8 TCellMap markers that
# removes cross-lineage twin states (Tisg, Tstr, Tn, ...) whose markers are
# shared -- yet deconvolution does not need unique genes, only signature
# columns that point in different directions.
#
# This prototype keeps the co-expressed genes and works on that geometry
# directly:
#
#   1. Build the matrix deconvolute() actually regresses on: the subclass
#      signature (arith / log means, filtered or not) on mk$geneset, in count
#      space, rows scaled as weight_method does.
#   2. Find the two cell types whose columns are closest in angle.
#   3. If that angle is below `angle_cutoff`, merge them into one cell type
#      (cell-count-weighted, exact for both the log means and the arithmetic
#      means) -- or, with action = "drop", remove the one with fewer cells.
#   4. Recompute and repeat until every pair is at least `angle_cutoff` apart.
#
# The default cutoff (25 deg) is below cellGeometry's diagnose() warning level
# of 30 deg: on the TCellMap depth1 markers, pairs at ~30 deg (Tisg, Tstr) are
# still estimated well, while the naive pair at 18.5 deg is not.
#
# Returns the cellMarkers object for deconvolve(), the mapping from each
# original cell type to its final one (merged name, or NA if dropped), and the
# merge/drop steps with their angles.
# ---------------------------------------------------------------------------

#' The matrix deconvolute() regresses on (genes x cell types).
signature_matrix <- function(mk, arith_mean = TRUE, use_filter = FALSE,
                             count_space = TRUE, weight_method = "equal") {
  X <- cellGeometry:::get_cellmat(mk, arith_mean, use_filter)
  if (count_space) X <- 2^X - 1
  if (identical(weight_method, "equal")) {
    w <- 1 / sqrt(rowSums(X^2)); w[!is.finite(w)] <- 0
    X <- X * w
  }
  X[rowSums(X != 0) > 0, , drop = FALSE]
}

#' Angles in degrees between the columns of a signature matrix.
signature_angles <- function(X) {
  n  <- sqrt(colSums(X^2))
  cs <- crossprod(X) / outer(n, n)
  acos(pmin(pmax(cs, -1), 1)) * 180 / pi
}

#' Merge two subclasses of a cellMarkers object into one.
#'
#' genemeans are means of log2(counts + 1) per cell, so the merged value is the
#' cell-count-weighted mean of the two. genemeans_ar are log2(mean count + 1),
#' so the counts are averaged on the linear scale first. Both are exact. The
#' noise-filtered matrices are merged the same way (approximate: reduceNoise()
#' is not linear). The merged type keeps the group of the larger contributor.
merge_subclasses <- function(mk, a, b, name = paste(a, b, sep = " + ")) {
  n <- as.numeric(mk$subclass_table[c(a, b)]); w <- n / sum(n)
  put <- function(M, v) {
    M[, a] <- v
    colnames(M)[colnames(M) == a] <- name
    M[, colnames(M) != b, drop = FALSE]
  }
  logm  <- function(M) if (is.null(M)) NULL else put(M, M[, a] * w[1] + M[, b] * w[2])
  arith <- function(M) if (is.null(M)) NULL else
    put(M, log2((2^M[, a] - 1) * w[1] + (2^M[, b] - 1) * w[2] + 1))
  mk$genemeans             <- logm(mk$genemeans)
  mk$genemeans_filtered    <- logm(mk$genemeans_filtered)
  mk$genemeans_ar          <- arith(mk$genemeans_ar)
  mk$genemeans_filtered_ar <- arith(mk$genemeans_filtered_ar)

  tab <- mk$subclass_table
  big <- c(a, b)[which.max(n)]
  tab[a] <- sum(n); names(tab)[names(tab) == a] <- name
  mk$subclass_table <- tab[names(tab) != b]
  if (!is.null(mk$cell_table)) {
    ct <- mk$cell_table
    grp <- as.character(ct[big])
    keep <- names(ct) != b
    nm <- names(ct)[keep]; nm[nm == a] <- name
    mk$cell_table <- factor(setNames(replace(as.character(ct[keep]), nm == name, grp), nm),
                            levels = levels(ct))
  }
  # per-subclass diagnostics no longer describe the merged type
  mk$best_angle <- NULL; mk$spillover <- NULL
  mk
}

#' Angle-based alternative to marker_pipeline().
#'
#' @param mk           merged cellMarkers (e.g. mergeMarkers(cd4, cd8))
#' @param angle_cutoff minimum angle (degrees) allowed between two cell types
#' @param action       "merge" closest pairs, or "drop" the smaller of the two
#' @param ...          the deconvolute() settings the angles are measured under
#' @return list(mk_deconv, map, steps, angles)
marker_pipeline_angle <- function(mk, angle_cutoff = 25,
                                  action = c("merge", "drop"),
                                  arith_mean = TRUE, use_filter = FALSE,
                                  count_space = TRUE, weight_method = "equal",
                                  verbose = TRUE) {
  action <- match.arg(action)
  types  <- colnames(mk$genemeans)
  map    <- setNames(types, types)            # original type -> final type
  steps  <- list()
  repeat {
    X <- signature_matrix(mk, arith_mean, use_filter, count_space, weight_method)
    A <- signature_angles(X); diag(A) <- Inf
    if (min(A) >= angle_cutoff || ncol(A) < 3) break
    ij <- which(A == min(A), arr.ind = TRUE)[1, ]
    a <- colnames(A)[ij[1]]; b <- colnames(A)[ij[2]]
    if (action == "merge") {
      name <- paste(a, b, sep = " + ")
      mk <- merge_subclasses(mk, a, b, name)
      map[map %in% c(a, b)] <- name
      what <- name
    } else {
      n <- mk$subclass_table[c(a, b)]
      drop <- names(n)[which.min(n)]
      mk <- cellGeometry::updateMarkers(mk, remove_subclass = drop, verbose = FALSE)
      map[map == drop] <- NA
      what <- drop
    }
    steps[[length(steps) + 1]] <- data.frame(step = length(steps) + 1, a = a, b = b,
                                             angle = round(min(A), 1), action = action,
                                             result = what)
    if (verbose) message(sprintf("%s: %s / %s at %.1f deg -> %s", action, a, b, min(A), what))
  }
  X <- signature_matrix(mk, arith_mean, use_filter, count_space, weight_method)
  A <- signature_angles(X)
  list(mk_deconv = mk, map = map,
       steps = if (length(steps)) do.call(rbind, steps) else NULL,
       angles = A)
}

#' Collapse a states x samples truth matrix onto a pipeline's final cell types
#' (merged types sum their parts; dropped types are removed).
map_truth <- function(truth, map) {
  map <- map[rownames(truth)]
  keep <- !is.na(map)
  out <- rowsum(truth[keep, , drop = FALSE], group = map[keep], reorder = FALSE)
  out
}
