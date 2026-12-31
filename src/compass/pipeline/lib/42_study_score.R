# ---------------------------------------------------------------------------
# 42_study_score.R -- metrics shared by every `compass study` score step
#
# Proportions (per unit, across states):
#   r2    1 - sum((truth - est)^2) / sum((truth - mean truth)^2); < 0 = worse than
#         guessing the unit's mean share
#   rmse  sqrt(mean((truth - est)^2)), in proportion units
#   r     Pearson correlation of truth and estimate across states
# A state missing on one side counts as 0 there.
# Single-cell samples (vs the held-out unit's real cells):
#   comp_tvd      total variation distance of state compositions (0 = same)
#   state_mean_r  per-state mean log expression r, weighted by real state size
#   cov_rel_err   ||cov(sample) - cov(real)||_F / ||cov(real)||_F on HVGs
#   lfc_r         r of (sample - atlas) with (real - atlas) mean log expression
#   auc           real vs sample classifier, logistic regression on 20 PCs, 5-fold CV
# Paired tests: Wilcoxon signed-rank over units, BH-adjusted within a table.
# ---------------------------------------------------------------------------

prop_metrics <- function(truth, est) {
  ok <- is.finite(truth) & is.finite(est)
  t <- truth[ok]; e <- est[ok]
  tibble::tibble(
    r2 = 1 - sum((t - e)^2) / max(sum((t - mean(t))^2), 1e-12),
    rmse = sqrt(mean((t - e)^2)),
    r = if (stats::sd(t) > 0 && stats::sd(e) > 0) stats::cor(t, e) else NA_real_
  )
}

#' Join estimates and truth on (keys..., state). States are the union of the
#' estimate's and the truth's for that unit and level; a missing one counts as 0.
#' est: keys (incl. unit, level) + state + est; truth: unit, level, state, prop.
join_truth <- function(est, truth, keys) {
  stopifnot(all(c("unit", "level") %in% keys))
  est <- dplyr::select(est, dplyr::all_of(c(keys, "state", "est")))
  truth <- dplyr::select(truth, unit, level, state, prop)
  st <- dplyr::distinct(dplyr::bind_rows(dplyr::distinct(est, unit, level, state), dplyr::distinct(truth, unit, level, state)))
  dplyr::distinct(est, dplyr::across(dplyr::all_of(keys))) |>
    dplyr::inner_join(st, by = c("unit", "level"), relationship = "many-to-many") |>
    dplyr::left_join(est, by = c(keys, "state")) |>
    dplyr::left_join(truth, by = c("unit", "level", "state")) |>
    dplyr::mutate(est = tidyr::replace_na(est, 0), prop = tidyr::replace_na(prop, 0))
}

#' Per-unit scores: metrics per sample, then the mean over a unit's samples.
unit_scores <- function(est, truth, keys) {
  j <- join_truth(est, truth, keys)
  j |>
    dplyr::group_by(dplyr::across(dplyr::all_of(keys))) |>
    dplyr::summarise(prop_metrics(prop, est), .groups = "drop") |>
    dplyr::group_by(dplyr::across(dplyr::all_of(setdiff(keys, "sample")))) |>
    dplyr::summarise(dplyr::across(c(r2, rmse, r), ~ mean(.x, na.rm = TRUE)), n_samples = dplyr::n(), .groups = "drop")
}

#' Several reference draws -> one estimate per sample and state: the mean over draws
#' (used by calibration, known_truth and sampling; scoring keeps the draws apart).
collapse_draws <- function(est) {
  if (!"draw" %in% names(est)) return(est)
  est |>
    dplyr::group_by(dplyr::across(-dplyr::any_of(c("draw", "est", "est_cells", "seconds")))) |>
    dplyr::summarise(est = mean(est), est_cells = mean(est_cells), n_draws = dplyr::n(), .groups = "drop")
}

#' Paired Wilcoxon of `arm` against `base` in column `by`, per group; for each
#' metric, `better` = units where arm beats base (lower is better for `lower`).
#' `cluster` (unit -> holdout group): units of one group (a donor's tissue blocks) are not
#' independent, so their scores are averaged first and n counts groups.
paired_tests <- function(scores, by, base, groups, metrics, lower = character(), cluster = NULL) {
  if (!is.null(cluster) && anyDuplicated(cluster[unique(scores$unit)])) {
    scores <- scores |> dplyr::mutate(unit = unname(cluster[unit])) |>
      dplyr::group_by(dplyr::across(dplyr::all_of(c(groups, "unit", by)))) |>
      dplyr::summarise(dplyr::across(dplyr::all_of(metrics), ~ mean(.x, na.rm = TRUE)), .groups = "drop")
  }
  arms <- setdiff(unique(scores[[by]]), base)
  out <- list()
  for (a in arms) for (m in metrics) {
    w <- scores |>
      dplyr::filter(.data[[by]] %in% c(a, base)) |>
      dplyr::select(dplyr::all_of(c(groups, "unit", by, m))) |>
      tidyr::pivot_wider(names_from = dplyr::all_of(by), values_from = dplyr::all_of(m))
    if (!all(c(a, base) %in% names(w))) next
    out[[length(out) + 1]] <- w |>
      dplyr::filter(is.finite(.data[[a]]), is.finite(.data[[base]])) |>
      dplyr::group_by(dplyr::across(dplyr::all_of(groups))) |>
      dplyr::summarise(
        arm = a, base = base, metric = m, n = dplyr::n(),
        median_arm = stats::median(.data[[a]]), median_base = stats::median(.data[[base]]),
        arm_better = sum(if (m %in% lower) .data[[a]] < .data[[base]] else .data[[a]] > .data[[base]]),
        p = if (dplyr::n() >= 3 && any(.data[[a]] != .data[[base]])) {
          suppressWarnings(stats::wilcox.test(.data[[a]], .data[[base]], paired = TRUE, exact = FALSE)$p.value)
        } else NA_real_,
        .groups = "drop")
  }
  r <- dplyr::bind_rows(out)
  if (nrow(r)) r$p_bh <- stats::p.adjust(r$p, "BH")
  r
}

# ---- single-cell sample metrics --------------------------------------------
CELL_METRICS <- c("comp_tvd", "state_mean_r", "cov_rel_err", "lfc_r", "auc", "bulk_pearson")
CELL_LOWER <- c("comp_tvd", "cov_rel_err", "auc")

lognorm <- function(X) {
  s <- Matrix::colSums(X); s[s == 0] <- 1
  log1p(t(t(X) / s) * 1e4)
}

top_hvgs <- function(X, n = 500, min_mean = 0.1, max_cells = 20000, seed = 1) {
  set.seed(seed)
  cells <- if (ncol(X) > max_cells) sample(ncol(X), max_cells) else seq_len(ncol(X))
  ln <- lognorm(X[, cells, drop = FALSE])
  mu <- Matrix::rowMeans(ln); v <- Matrix::rowMeans(ln^2) - mu^2
  names(sort(v[mu > min_mean], decreasing = TRUE))[seq_len(min(n, sum(mu > min_mean)))]
}

tvd <- function(a, b) {
  s <- union(names(a), names(b)); a <- a[s]; b <- b[s]
  a[is.na(a)] <- 0; b[is.na(b)] <- 0
  0.5 * sum(abs(a / sum(a) - b / sum(b)))
}

cv_auc <- function(A, B, npc = 20, folds = 5, seed = 1) {   # cells x features
  set.seed(seed)
  y <- c(rep(1, nrow(A)), rep(0, nrow(B)))
  M <- scale(rbind(A, B)); M[!is.finite(M)] <- 0
  pcs <- stats::prcomp(M, rank. = min(npc, ncol(M) - 1))$x
  f <- sample(rep(seq_len(folds), length.out = length(y))); sc <- numeric(length(y))
  for (k in seq_len(folds)) {
    d <- data.frame(y = y, pcs); tr <- f != k
    m <- suppressWarnings(stats::glm(y ~ ., data = d[tr, ], family = stats::binomial))
    sc[!tr] <- stats::predict(m, d[!tr, ], type = "response")
  }
  r <- rank(sc); (sum(r[y == 1]) - sum(y) * (sum(y) + 1) / 2) / (sum(y) * sum(y == 0))
}

#' Metrics of one sample of cells against the held-out unit's real cells.
#' ls, lr: genes x cells log-normalised (same genes); ss, sr: their states;
#' atlas_mean: mean log expression of the atlas on those genes.
cell_metrics <- function(ls, ss, lr, sr, atlas_mean, pb_sample = NULL, bulk = NULL) {
  common <- intersect(unique(ss), unique(sr)); w <- table(sr)[common]
  smr <- if (length(common)) stats::weighted.mean(vapply(common, function(k) suppressWarnings(
    stats::cor(rowMeans(ls[, ss == k, drop = FALSE]), rowMeans(lr[, sr == k, drop = FALSE]))), 0), w, na.rm = TRUE) else NA
  cr <- stats::cov(t(lr)); cs <- stats::cov(t(ls))
  tibble::tibble(
    comp_tvd = tvd(prop.table(table(ss)), prop.table(table(sr))),
    state_mean_r = smr,
    cov_rel_err = norm(cs - cr, "F") / norm(cr, "F"),
    lfc_r = stats::cor(rowMeans(ls) - atlas_mean, rowMeans(lr) - atlas_mean),
    auc = cv_auc(t(lr), t(ls)),
    bulk_pearson = if (!is.null(pb_sample) && !is.null(bulk)) {
      g <- intersect(names(pb_sample), names(bulk)); a <- log1p(pb_sample[g] / sum(pb_sample[g]) * 1e6)
      bb <- log1p(bulk[g] / sum(bulk[g]) * 1e6); k <- a > 0 | bb > 0; stats::cor(a[k], bb[k])
    } else NA_real_
  )
}

#' One-line markdown table (pipes escaped).
md_table <- function(df, digits = 3) {
  df <- dplyr::mutate(df, dplyr::across(dplyr::where(is.numeric), ~ signif(.x, digits)))
  esc <- function(x) gsub("|", "\\|", as.character(x), fixed = TRUE)
  c(paste0("| ", paste(esc(names(df)), collapse = " | "), " |"),
    paste0("|", paste(rep(" --- ", ncol(df)), collapse = "|"), "|"),
    apply(df, 1, function(r) paste0("| ", paste(esc(r), collapse = " | "), " |")))
}

#' test.json: what the figure scripts (scripts/figures/) need to know about a test,
#' written next to its scores so a figure can be redrawn without the pipeline.
write_test_json <- function(t, out, ...) {
  x <- c(list(id = t$id, type = t$type, dataset = t$dataset, section = t$section %||% ""), list(...))
  jsonlite::write_json(x, file.path(out, "test.json"), auto_unbox = TRUE, null = "null", pretty = TRUE)
}
