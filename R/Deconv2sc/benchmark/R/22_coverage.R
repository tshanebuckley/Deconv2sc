# ---------------------------------------------------------------------------
# 22_coverage.R -- 95% interval coverage of state abundances
#
# The intervals come from cellGeometry's OWN standard errors, not from
# resampling. se(fit, type = "var.e") is the package default and the one its
# documentation recommends as most accurate; it returns ONE SE PER CELL
# SUBCLASS (a vector), pooled across samples. The alternatives -- "OLS" and the
# heteroscedasticity-consistent "HC0"/"HC2"/"HC3" -- return a per-subclass,
# per-sample matrix, which is more granular but, per the package docs,
# considerably noisier. Set scoring$se_type to switch.
#
# WHAT COVERAGE MEANS HERE
#
#     coverage = (1 / (K*J)) * sum_{k,j} 1{ truth[k,j] in CI[k,j] }
#
# Only a simulation makes this computable, because only there is truth[k,j]
# known. Near 0.95 means the standard errors are honest; below means they are
# too tight and anything downstream that treats them as a prior will be
# overconfident; above means they are conservative.
#
# >>> ALWAYS REPORT COVERAGE WITH MEAN INTERVAL WIDTH. <<< The interval [0,1]
# has perfect coverage and zero content. The claim worth making is "94%
# coverage at a mean width of 3.1 percentage points", and both columns sit in
# coverage_overall.csv for that reason.
#
# UNIT CONVERSION. cellGeometry's SEs are on the CELL COUNT scale, while the
# benchmark scores proportions. A count interval [lo, hi] for sample j is
# mapped to proportions by dividing by that sample's total estimated count.
# That treats the denominator as fixed and so slightly understates the width;
# the error is second-order whenever one state is not most of the sample, which
# holds here (largest mean truth is ~17%). Noted rather than corrected because
# a delta-method correction needs the full covariance, which se() does not
# expose.
# ---------------------------------------------------------------------------

#' Coverage from explicit interval bounds.
#' @param lower,upper,truth states x samples matrices on the SAME scale
coverage_from_ci <- function(lower, upper, truth, level = 0.95, scale = 100) {
  ks <- Reduce(intersect, list(rownames(lower), rownames(upper), rownames(truth)))
  js <- Reduce(intersect, list(colnames(lower), colnames(upper), colnames(truth)))
  if (!length(ks) || !length(js))
    stop("coverage: intervals and truth share no states/samples")
  if (length(ks) < nrow(truth))
    say(sprintf("coverage: %d of %d states matched to the truth table",
                length(ks), nrow(truth)))

  lo <- lower[ks, js, drop = FALSE] * scale
  hi <- upper[ks, js, drop = FALSE] * scale
  tv <- truth[ks, js, drop = FALSE] * scale

  cells <- expand.grid(state = ks, sample = js, stringsAsFactors = FALSE) |>
    tibble::as_tibble() |>
    dplyr::mutate(truth = as.vector(tv), lower = as.vector(lo), upper = as.vector(hi),
                  width = as.vector(hi - lo),
                  covered = as.vector(tv >= lo & tv <= hi),
                  # signed distance outside the interval, 0 when covered --
                  # shows whether misses are near-misses or structural
                  miss_by = pmax(as.vector(lo - tv), as.vector(tv - hi), 0))

  by_state <- cells |>
    dplyr::group_by(state) |>
    dplyr::summarise(n = dplyr::n(), coverage = mean(covered),
                     mean_width = mean(width), mean_truth = mean(truth),
                     mean_miss  = mean(miss_by), .groups = "drop")

  n <- nrow(cells); p <- mean(cells$covered)
  overall <- tibble::tibble(
    level = level, n_cells = n, coverage = p,
    # Wald interval on the coverage estimate; cells within a sample are
    # negatively correlated (they sum to 1), so treat it as indicative only
    coverage_se = sqrt(p * (1 - p) / n),
    mean_width = mean(cells$width), median_width = stats::median(cells$width))

  list(cells = cells, by_state = by_state, overall = overall)
}

#' Interval from a point estimate and a standard error, for when confint() is
#' unavailable. Uses the same t quantile cellGeometry does -- qt(a, rdf) with
#' rdf = nrow(X) - ncol(X) -- rather than qnorm, which would be about 0.5%
#' narrow at a typical rdf of ~220. Pass rdf = Inf for the normal case.
coverage_from_se <- function(est, se, truth, level = 0.95, scale = 100, rdf = Inf) {
  z <- stats::qt(1 - (1 - level) / 2, rdf)
  se_mat <- .broadcast_se(se, est)
  lo <- pmax(est - z * se_mat, 0)      # abundances cannot be negative
  hi <- est + z * se_mat
  dimnames(lo) <- dimnames(hi) <- dimnames(est)
  coverage_from_ci(lo, hi, truth, level = level, scale = scale)
}

#' A per-state SE vector becomes a states x samples matrix.
.broadcast_se <- function(se, est) {
  if (is.matrix(se)) {
    if (nrow(se) != nrow(est) && ncol(se) == nrow(est)) se <- t(se)
    k <- intersect(rownames(se), rownames(est))
    out <- matrix(NA_real_, nrow(est), ncol(est), dimnames = dimnames(est))
    out[k, ] <- se[k, colnames(est), drop = FALSE]
    return(out)
  }
  v <- as.numeric(se); names(v) <- names(se)
  if (is.null(names(v))) {
    if (length(v) != nrow(est)) stop(".broadcast_se(): unnamed SE of wrong length")
    names(v) <- rownames(est)
  }
  matrix(v[rownames(est)], nrow(est), ncol(est), dimnames = dimnames(est))
}
