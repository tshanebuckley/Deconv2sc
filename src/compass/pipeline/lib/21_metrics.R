# ---------------------------------------------------------------------------
# 21_metrics.R -- R^2 and RMSE on cell-type proportions
#
# WHAT IS COMPARED
#   truth  the cell-type proportions of the SINGLE-CELL data that generated
#          each pseudo-bulk sample (states x samples)
#   est    the deconvolution estimate for the same sample  (states x samples)
#
# Both are fractions summing to 1 down each column. RMSE is reported in
# PERCENTAGE POINTS (x100), the convention in the deconvolution literature and
# the scale of the collaborator's own ct_stats table, so the numbers are
# directly comparable to theirs.
#
# R^2 IS THE COEFFICIENT OF DETERMINATION
#
#     R2 = 1 - SS_res / SS_tot = 1 - sum((t - e)^2) / sum((t - mean(t))^2)
#
# NOT the squared Pearson correlation. cor^2 is invariant to any affine map
# e -> a*e + b, so a method that gets every proportion wrong by a constant
# factor still scores 1.0; the coefficient of determination charges for bias
# and scale error and can go negative when the estimate is worse than
# predicting the mean composition. Both are reported and the gap between them
# (`pearson_r2 - r2`) is exactly the bias-plus-scale component.
#
# THREE GRANULARITIES, because they answer different questions:
#   pooled     one number per method -- the headline, and what the bar graph shows
#   per_sample is the method stable across mixtures?  (also gives the SEM for
#              the error bars on the bar graph)
#   per_state  which cell types is it failing on?  Compare to the collaborator's
#              ct_stats: rare states such as CD4_c11_Tisg and CD8_c10_Teff_CD244
#              are where methods diverge.
#
# Note: SS_tot differs between granularities. Pooled uses the grand mean over
# all state x sample cells, so between-state variation inflates it and R^2
# looks generous. Per-state uses that state's own mean across samples, which is
# the harder and more informative test. Quote the pooled value but say which.
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# UNITS: the truth is a CELL fraction, and not every method returns one
#
# `sim_counts` is a count of CELLS, so the truth is a cell fraction. The
# methods are not consistent about what they return:
#
#   COMPASS     cellGeometry's $subclass$output is cell counts   -> cell
#   MuSiC       cell-type proportions (its cell-size factor converts)  -> cell
#   Bisque      cell proportions                                 -> cell
#   BayesPrism  theta is an mRNA fraction                        -> mRNA
#   CIBERSORTx  relative fractions in signature space, ~mRNA      -> mRNA
#
# The two differ by mean mRNA content per state. Writing lbar_k for the mean
# library size of state k,
#
#     p_mrna[k] = p_cell[k] * lbar_k / sum_k'( p_cell[k'] * lbar_k' )
#
# so to get back to a cell fraction you divide by lbar_k and renormalise.
# Across these T-cell states lbar_k spans roughly 2-3x, so scoring an mRNA
# fraction against a cell-fraction truth charges BayesPrism and CIBERSORTx for
# a units mismatch and reads as bias. config.yml: methods$<m>$abundance_kind
# declares which a method returns, scoring$convert_mrna_to_cell switches the
# correction on.
#
# The correction is approximate: lbar_k comes from the reference atlas, so it
# assumes capture efficiency is the same in the atlas and in the bulk. For
# pseudo-bulk built by summing atlas cells that holds by construction, which is
# exactly our case; for real bulk it is an assumption worth stating.
# ---------------------------------------------------------------------------

#' Convert an mRNA-fraction estimate to a cell fraction.
#' @param p states x samples mRNA fractions
#' @param lib_per_state named mean library size per state
mrna_to_cell_fraction <- function(p, lib_per_state) {
  if (is.null(lib_per_state)) {
    say("units: no per-state library sizes available -- leaving the estimate as an mRNA fraction")
    return(p)
  }
  k <- intersect(rownames(p), names(lib_per_state))
  if (length(k) < nrow(p)) {
    say(sprintf(
      "units: %d of %d states have a library size; others left unscaled",
      length(k), nrow(p)
    ))
  }
  out <- p
  out[k, ] <- p[k, , drop = FALSE] / as.numeric(lib_per_state[k])
  say(sprintf(
    "units: mRNA -> cell fraction (library size %.0f-%.0f across states)",
    min(lib_per_state[k]), max(lib_per_state[k])
  ))
  renorm_cols(out, total = 1)
}

#' Lineage of each state, from the compartment prefixes in simulation$files.
#' TCellMap state names carry it ("CD4_c0_Tcm", "CD8_c1_Tex"), so no extra
#' metadata is needed. Falls back to the text before the first underscore.
state_lineage <- function(states, compartments = NULL) {
  out <- rep(NA_character_, length(states))
  if (!is.null(compartments)) {
    for (cmp in compartments) out[startsWith(states, cmp)] <- cmp
  }
  miss <- is.na(out)
  if (any(miss)) out[miss] <- sub("_.*$", "", states[miss])
  out
}

#' Pooled metrics within each lineage, plus an "All" row for the whole panel.
#'
#' The headline number stays the pooled one over all states -- that is the
#' benchmark. The per-lineage rows answer a different and useful question:
#' CD4 contributes 12 states and CD8 contributes 14, with different degrees of
#' collinearity between them, so one lineage can be markedly harder than the
#' other and the pooled figure hides that.
#'
#' Each lineage's rows are renormalised to sum to 1 WITHIN the lineage before
#' scoring, so a CD4 R^2 is not penalised by error in the CD4:CD8 split itself.
#' The "All" row keeps the joint normalisation and so does carry it.
#'
#' >>> DO NOT READ "All" AND THE LINEAGE ROWS AS COMPARABLE. <<< They differ in
#' two ways that both flatter "All":
#'
#'   RMSE scale.  In "All" the 26 proportions sum to 100, so each is ~3.8% on
#'     average; within CD4 the 12 sum to 100, averaging ~8.3%. Absolute errors
#'     in percentage points are mechanically smaller in the pooled version. On
#'     the real CD4+CD8 fit: All 1.33 pp vs CD4 2.82 pp and CD8 2.32 pp -- most
#'     of that gap is the denominator, not accuracy.
#'   SS_tot.  Pooling adds between-lineage variation to the total sum of
#'     squares, and the CD4:CD8 split is the easiest thing in the problem to get
#'     right, so R^2 rises: All 0.742 against CD4 0.667 and CD8 0.696.
#'
#' Compare methods WITHIN a panel, never across panels.
score_by_lineage <- function(est, truth, compartments = NULL, scale = 100) {
  a <- align_rows(est, truth)
  a2 <- align_cols(a$a, a$b)
  e <- a2$a
  tr <- a2$b
  lin <- state_lineage(rownames(e), compartments)

  rows <- list(dplyr::mutate(score_proportions(e, tr, scale)$pooled, lineage = "All"))
  for (L in sort(unique(lin[!is.na(lin)]))) {
    k <- which(lin == L)
    if (length(k) < 2L) next
    rows[[length(rows) + 1L]] <- dplyr::mutate(
      score_proportions(
        renorm_cols(e[k, , drop = FALSE], 1),
        renorm_cols(tr[k, , drop = FALSE], 1), scale
      )$pooled,
      lineage = L
    )
  }
  dplyr::bind_rows(rows)
}

.r2 <- function(t, e) {
  ss <- sum((t - mean(t))^2)
  if (ss <= 0) NA_real_ else 1 - sum((t - e)^2) / ss
}
.rmse <- function(t, e) sqrt(mean((t - e)^2))
.pr2 <- function(t, e) {
  r <- suppressWarnings(stats::cor(t, e))
  if (is.na(r)) NA_real_ else r^2
}

#' @param est   states x samples, estimated proportions
#' @param truth states x samples, true proportions
#' @param scale multiplier applied before scoring; 100 -> percentage points
#' @return list(pooled, per_sample, per_state) of tibbles
score_proportions <- function(est, truth, scale = 100) {
  a <- align_rows(est, truth)
  a2 <- align_cols(a$a, a$b)
  e <- a2$a * scale
  t <- a2$b * scale

  if (nrow(e) < nrow(est)) {
    say(sprintf(
      "scoring: %d of %d estimated states matched the truth table",
      nrow(e), nrow(est)
    ))
  }

  per_sample <- tibble::tibble(
    sample     = colnames(e),
    n_states   = nrow(e),
    r2         = vapply(seq_len(ncol(e)), function(j) .r2(t[, j], e[, j]), numeric(1)),
    rmse       = vapply(seq_len(ncol(e)), function(j) .rmse(t[, j], e[, j]), numeric(1)),
    pearson_r2 = vapply(seq_len(ncol(e)), function(j) .pr2(t[, j], e[, j]), numeric(1))
  )

  per_state <- tibble::tibble(
    state       = rownames(e),
    lineage     = state_lineage(rownames(e)),
    n_samples   = ncol(e),
    mean_truth  = rowMeans(t),
    mean_est    = rowMeans(e),
    bias        = rowMeans(e) - rowMeans(t),
    r2          = vapply(seq_len(nrow(e)), function(i) .r2(t[i, ], e[i, ]), numeric(1)),
    rmse        = vapply(seq_len(nrow(e)), function(i) .rmse(t[i, ], e[i, ]), numeric(1)),
    pearson_r2  = vapply(seq_len(nrow(e)), function(i) .pr2(t[i, ], e[i, ]), numeric(1))
  )

  pooled <- tibble::tibble(
    n_states = nrow(e), n_samples = ncol(e),
    r2 = .r2(as.vector(t), as.vector(e)),
    rmse = .rmse(as.vector(t), as.vector(e)),
    pearson_r2 = .pr2(as.vector(t), as.vector(e)),
    # across-sample spread of the per-sample metric -> error bars on the figure
    r2_mean = mean(per_sample$r2, na.rm = TRUE),
    r2_sem = stats::sd(per_sample$r2, na.rm = TRUE) / sqrt(ncol(e)),
    rmse_mean = mean(per_sample$rmse, na.rm = TRUE),
    rmse_sem = stats::sd(per_sample$rmse, na.rm = TRUE) / sqrt(ncol(e)),
    scale = if (scale == 100) "percentage points" else as.character(scale)
  )

  list(pooled = pooled, per_sample = per_sample, per_state = per_state)
}

#' Long-format estimate vs truth, one row per state x sample.
#' Mirrors the collaborator's `tidy_df` (sampleID | cell | obs | pred) so the
#' two can be compared directly.
tidy_proportions <- function(est, truth, scale = 100) {
  a <- align_rows(est, truth)
  a2 <- align_cols(a$a, a$b)
  expand.grid(
    cell = rownames(a2$a), sampleID = colnames(a2$a),
    stringsAsFactors = FALSE
  ) |>
    tibble::as_tibble() |>
    dplyr::mutate(
      obs = as.vector(a2$b * scale),
      pred = as.vector(a2$a * scale)
    )
}


# ---------------------------------------------------------------------------
# A confidence interval on R^2 and RMSE, for the methods that report an SE
#
# COMPASS is the only method here that reports uncertainty on its abundances,
# so it is the only one that can carry an interval on the SCORE. The interval
# is obtained by propagating cellGeometry's own standard errors through the
# metric: draw abundances from t(rdf) centred on the estimate and scaled by
# se(), clamp at zero, renormalise to the simplex, recompute R^2 and RMSE, and
# take quantiles of the resulting distribution.
#
# THIS IS NOT A BOOTSTRAP. Nothing is re-deconvoluted and the bulk is never
# resampled; the deconvolution runs exactly once. All that happens is that the
# uncertainty cellGeometry already reports is pushed through a downstream
# function. That is cheap -- the metric is a handful of arithmetic over a
# 26 x 25 matrix -- so n_draws can be large without costing anything.
#
# What it does and does not cover: it propagates the regression uncertainty in
# the abundances, which is what se() measures. It does not cover signature
# error, reference-bulk mismatch, or the compensation step, so read it as "how
# much does the score move given the uncertainty the model reports", not as a
# total error bar.
#
# >>> IT IS NOT CENTRED ON THE POINT ESTIMATE, AND IT SHOULD NOT BE. <<<
# The point estimate is the fitted solution; perturbing the abundances away
# from it almost always makes agreement with the truth worse. On the CD4 fit in
# the simulation files only 1.8% of 1,500 draws beat the point R^2 (point
# +0.667, draw mean +0.610). So the interval runs DOWNWARD from the point for
# R^2 and UPWARD for RMSE, and `r2_hi` will usually sit below the observed
# `r2`. It answers "how far could this score fall given the uncertainty the
# model reports", not "where is the true score". Do not symmetrise it, and do
# not describe it in text as a confidence interval on R^2 without that gloss.
#
# The draws ignore the correlation between states within a sample (se() exposes
# only the diagonal of the covariance, not the full matrix). Abundances are
# negatively correlated through the sum-to-one constraint, so independent draws
# followed by renormalisation overstate the independent jitter slightly; the
# interval is therefore mildly conservative. Noted rather than corrected,
# because the off-diagonal terms are not retrievable from se().
# ---------------------------------------------------------------------------

#' @param est,se,truth states x samples; se on the same (proportion) scale
#' @param rdf residual df from the fit; Inf gives normal draws
#' @return one-row tibble with r2/rmse quantiles, or NULL if se is unusable
metric_ci_from_se <- function(est, se, truth, rdf = Inf, level = 0.95,
                              n_draws = 2000L, scale = 100, seed = 43L) {
  if (is.null(se)) {
    return(NULL)
  }
  a <- align_rows(est, truth)
  a2 <- align_cols(a$a, a$b)
  e <- a2$a
  tr <- a2$b
  s <- .broadcast_se(se, e)
  if (all(!is.finite(s))) {
    return(NULL)
  }
  s[!is.finite(s)] <- 0

  set.seed(seed)
  K <- nrow(e)
  J <- ncol(e)
  r2 <- numeric(n_draws)
  rm_ <- numeric(n_draws)
  for (m in seq_len(n_draws)) {
    jitter <- matrix(stats::rt(K * J, df = if (is.finite(rdf)) rdf else 1e6), K, J)
    d <- pmax(e + s * jitter, 0)
    d <- renorm_cols(d, total = 1)
    r2[m] <- .r2(as.vector(tr * scale), as.vector(d * scale))
    rm_[m] <- .rmse(as.vector(tr * scale), as.vector(d * scale))
  }
  q <- c((1 - level) / 2, 1 - (1 - level) / 2)
  tibble::tibble(
    r2_lo = unname(stats::quantile(r2, q[1], na.rm = TRUE)),
    r2_hi = unname(stats::quantile(r2, q[2], na.rm = TRUE)),
    rmse_lo = unname(stats::quantile(rm_, q[1], na.rm = TRUE)),
    rmse_hi = unname(stats::quantile(rm_, q[2], na.rm = TRUE)),
    ci_level = level, ci_draws = n_draws, ci_rdf = rdf,
    ci_source = "propagated cellGeometry se()"
  )
}

# ---------------------------------------------------------------------------
# States a method does not report
#
# A method can return fewer states than the truth has -- COMPASS's
# marker_pipeline() drops cell types whose signature it cannot separate, and a
# CIBERSORTx signature can lose one. scoring$missing_states decides how that is
# scored, and it is logged for every fit where it matters:
#
#   "zero" (default)  the missing state is an estimate of 0. Every method is
#                     scored on the same full set of truth states, so a method
#                     that drops a state pays for the cells it cannot place.
#   "drop"            score only the states the method reports, renormalising
#                     the truth AND the estimate to sum to 1 over them. Answers
#                     "how well does it apportion what it does model", on a
#                     smaller and easier problem than the other methods face.
# ---------------------------------------------------------------------------
reconcile_states <- function(est, truth, policy = "zero", label = "") {
  policy <- match.arg(policy, c("zero", "drop"))
  miss <- setdiff(rownames(truth), rownames(est))
  if (!length(miss)) {
    return(list(est = est, truth = truth))
  }
  share <- mean(colSums(truth[miss, , drop = FALSE])) * 100
  say(sprintf(
    "  %s: %d of %d truth state(s) not reported (%.1f%% of cells on average) -> '%s': %s",
    label, length(miss), nrow(truth), share, policy, paste(miss, collapse = ", ")
  ))
  if (policy == "zero") {
    pad <- matrix(0, length(miss), ncol(est), dimnames = list(miss, colnames(est)))
    list(
      est = rbind(est, pad)[c(rownames(truth), setdiff(rownames(est), rownames(truth))), , drop = FALSE],
      truth = truth
    )
  } else {
    k <- intersect(rownames(truth), rownames(est))
    list(est = renorm_cols(est[k, , drop = FALSE], 1), truth = renorm_cols(truth[k, , drop = FALSE], 1))
  }
}
