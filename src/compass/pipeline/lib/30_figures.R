# ---------------------------------------------------------------------------
# 30_figures.R -- the deliverables
#
#   fig_metrics_bars.png  R^2 and RMSE per deconvolution method   <- the ask
#   fig_compass_se.png    per-state COMPASS estimate +/- the cellGeometry SE,
#                         with the single-cell truth overlaid
#   fig_scatter.png       estimate vs truth, one panel per method
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({ library(ggplot2); library(scales) })

METHOD_ORDER <- c("MuSiC", "NNLS", "Bisque", "CIBERSORTx", "BayesPrism", "COMPASS")

theme_bench <- function(base_size = 11) {
  theme_bw(base_size = base_size) +
    theme(panel.grid.major.x = element_blank(),
          panel.grid.minor   = element_blank(),
          strip.background   = element_rect(fill = "grey92", colour = NA),
          strip.text         = element_text(face = "bold"),
          axis.text.x        = element_text(angle = 30, hjust = 1),
          legend.position    = "top")
}

.order_methods <- function(x)
  factor(x, levels = c(intersect(METHOD_ORDER, unique(x)),
                       setdiff(unique(x), METHOD_ORDER)))

#' R^2 and RMSE per method.
#'
#' WHISKERS: the score interval propagated from cellGeometry's se() through the
#' metric (see metric_ci_from_se in 21_metrics.R). Only methods that report an
#' uncertainty get one -- in practice COMPASS alone; MuSiC, Bisque,
#' BayesPrism's point theta and CIBERSORTx return a point estimate and nothing
#' else, so their bars are drawn bare. That asymmetry is a result, not a
#' plotting gap, and it is the concrete form of the "usable as a prior" claim.
#'
#' THE WHISKER IS ONE-SIDED, BY CONSTRUCTION. Perturbing the abundances within
#' their standard errors almost always makes agreement with the truth WORSE --
#' only ~2% of draws beat the point estimate -- so the whole propagated interval
#' sits BELOW the bar for R^2 and ABOVE it for RMSE. On the real merged fit the
#' point R^2 is +0.618 while the interval is [+0.497, +0.593]: the point is not
#' inside its own "interval", and it never will be.
#'
#' It is therefore NOT DRAWN by default. A whisker on a benchmark bar is read as
#' the precision of the estimate, and this quantity is not that -- it is the
#' fragility of the score under the model's own parameter noise. The cellGeometry
#' 95% intervals are shown on fig_compass_se.png instead, per cell state against
#' the truth, where they are a genuine interval on a genuine parameter and where
#' the coverage number comes from. The propagated bounds stay in
#' metrics_pooled.csv (r2_lo/r2_hi/rmse_lo/rmse_hi) whatever `ci_style` says.
#'
#' An earlier version drew the full interval clamped to touch the bar, which put
#' the bar at one end of the whisker every time and read like a plotting bug.
#'
#' @param ci_style "none" (default) no whisker; "downside" a one-sided range
#'   from the bar to the degraded bound, capped only at the far end; "interval"
#'   the raw propagated quantiles, which will float clear of the bar.
#'
#' PARTIAL RUNS: methods absent from `pooled` are simply not drawn, and rows
#' without a finite score are dropped, so this renders correctly while other
#' Slurm jobs are still queued.
#'
#' @param split_by_lineage FALSE (default) shows the pooled 26-state benchmark
#'   in one panel. TRUE adds a CD4 panel and a CD8 panel beside it, scored
#'   within each lineage -- useful because the two differ in state count and
#'   collinearity, so one is usually harder than the other.
plot_metrics_bars <- function(pooled, level = 0.95, split_by_lineage = FALSE,
                              ci_style = c("none", "downside", "interval"),
                              file = NULL, width = NULL, height = 6, dpi = 300) {
  # fail loudly on a typo in config.yml rather than silently drawing something
  # other than what was asked for
  ci_style <- match.arg(ci_style)
  # Tolerate a partially finished run: keep only rows with a usable score, and
  # treat the CI columns as optional so the figure renders while other methods
  # are still queued.
  need <- c("method", "resolution", "r2", "rmse")
  if (!all(need %in% names(pooled)))
    stop("plot_metrics_bars(): missing ", paste(setdiff(need, names(pooled)), collapse = ", "))
  for (cc in c("r2_lo", "r2_hi", "rmse_lo", "rmse_hi"))
    if (!cc %in% names(pooled)) pooled[[cc]] <- NA_real_

  has_lin <- "lineage" %in% names(pooled)
  if (!has_lin) pooled$lineage <- "All"
  # the pooled "All" row is the benchmark; lineage panels are the breakdown
  if (!split_by_lineage) pooled <- dplyr::filter(pooled, .data$lineage == "All")

  d <- pooled |>
    dplyr::filter(is.finite(.data$r2) | is.finite(.data$rmse)) |>
    dplyr::select(dplyr::all_of(c(need, "lineage", "r2_lo", "r2_hi", "rmse_lo", "rmse_hi"))) |>
    dplyr::mutate(panel = if (dplyr::n_distinct(.data$resolution) > 1L)
                            paste(.data$resolution, .data$lineage) else .data$lineage,
                  # grouped by resolution, then the pooled "All" panel before
                  # the lineages: depth1 All, depth1 CD4, depth1 CD8, depth2 All ...
                  .ord = order(.data$resolution, .data$lineage != "All", .data$lineage),
                  panel = factor(.data$panel, levels = unique(.data$panel[.data$.ord]))) |>
    dplyr::select(-".ord")
  if (!nrow(d)) { say("figure: no scored methods yet -- nothing to plot"); return(invisible(NULL)) }

  n_ci <- sum(is.finite(d$r2_lo))
  say(sprintf("figure: %d method(s) x %d resolution(s); %d with a propagated CI",
              dplyr::n_distinct(d$method), dplyr::n_distinct(d$resolution), n_ci))

  d <- d |>
    tidyr::pivot_longer(c("r2", "rmse"), names_to = "metric", values_to = "value") |>
    dplyr::mutate(
      # R^2 degrades downward, RMSE upward -- keep only the degraded bound and
      # draw from the bar to it (see header on ci_style)
      lo = dplyr::if_else(.data$metric == "r2", .data$r2_lo,  .data$value),
      hi = dplyr::if_else(.data$metric == "r2", .data$value,  .data$rmse_hi),
      method = .order_methods(.data$method),
      metric = factor(.data$metric, levels = c("r2", "rmse"),
                      labels = c("R^2", "RMSE"))) |>
    dplyr::filter(is.finite(.data$value))

  if (identical(ci_style, "interval")) {
    d$lo <- dplyr::if_else(d$metric == levels(d$metric)[1], d$r2_lo, d$rmse_lo)
    d$hi <- dplyr::if_else(d$metric == levels(d$metric)[1], d$r2_hi, d$rmse_hi)
  } else if (identical(ci_style, "none")) {
    d$lo <- NA_real_; d$hi <- NA_real_
  }

  p <- ggplot(d, aes(x = .data$method, y = .data$value, fill = .data$method)) +
    geom_col(width = 0.7, colour = "grey20", linewidth = 0.25, show.legend = FALSE) +
    # linerange, not errorbar: a cap at the bar end would imply a two-sided
    # interval, which this is not
    geom_linerange(aes(ymin = .data$lo, ymax = .data$hi),
                   linewidth = 0.5, colour = "grey15", na.rm = TRUE) +
    geom_segment(aes(x = as.numeric(.data$method) - 0.11,
                     xend = as.numeric(.data$method) + 0.11,
                     y = dplyr::if_else(.data$metric == levels(.data$metric)[1],
                                        .data$lo, .data$hi),
                     yend = dplyr::if_else(.data$metric == levels(.data$metric)[1],
                                           .data$lo, .data$hi)),
                 linewidth = 0.5, colour = "grey15", na.rm = TRUE, inherit.aes = FALSE) +
    geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey40") +
    facet_grid(metric ~ panel, scales = "free", space = "free_x",
               labeller = labeller(metric = label_parsed)) +
    scale_fill_brewer(palette = "Set2", drop = TRUE) +
    # No subtitle by request. R^2 is 1 - SS_res/SS_tot and RMSE is in percentage
    # points; whiskers are the score interval propagated from cellGeometry se()
    # for the methods that report one. State that in the figure caption, since
    # the plot no longer carries it.
    labs(x = NULL, y = NULL,
         title = "Deconvolution accuracy against single-cell cell-type proportions") +
    theme_bench()

  if (is.null(width)) width <- 3 + 2.6 * dplyr::n_distinct(d$panel)
  .save(p, file, width, height, dpi)
}

#' COMPASS estimates with cellGeometry's uncertainty, truth overlaid.
#'
#' This is the ONLY figure with method-supplied uncertainty, because COMPASS is
#' the only method here that reports any: MuSiC, Bisque, BayesPrism's point
#' theta and CIBERSORTx all return an estimate and nothing else. That asymmetry
#' is a result, not a gap in the plotting -- a downstream prior needs a spread,
#' and four of the five cannot supply one.
#'
#' @param bars "ci" -> the confint() interval whose coverage coverage_overall.csv
#'   reports, so figure and table describe the same object; "se" -> +/- 1 se().
plot_compass_se <- function(se_tbl, bars = "ci", level = 0.95, file = NULL,
                            width = 9, height = 6, dpi = 300) {
  have_ci <- all(c("mean_lower", "mean_upper") %in% names(se_tbl)) &&
             any(is.finite(se_tbl$mean_lower))
  if (identical(bars, "ci") && !have_ci) {
    say("figure: no confint bounds in the table -- falling back to +/- 1 SE")
    bars <- "se"
  }

  if (!"lineage" %in% names(se_tbl))
    se_tbl$lineage <- state_lineage(se_tbl$state)
  multi_res <- "resolution" %in% names(se_tbl) && dplyr::n_distinct(se_tbl$resolution) > 1L
  se_tbl$panel <- if (multi_res) paste(se_tbl$resolution, se_tbl$lineage) else se_tbl$lineage
  # height follows the longest panel so state labels never overlap
  n_rows <- max(table(se_tbl$panel))
  height <- max(height, 1.6 + 0.24 * n_rows * ceiling(dplyr::n_distinct(se_tbl$panel) / 2))

  d <- se_tbl |>
    dplyr::mutate(state = tidytext_reorder(.data$state, .data$mean_truth, .data$panel),
                  lo = if (identical(bars, "ci")) pmax(.data$mean_lower, 0)
                       else pmax(.data$mean_est - .data$mean_se, 0),
                  hi = if (identical(bars, "ci")) .data$mean_upper
                       else .data$mean_est + .data$mean_se)

  sub <- if (identical(bars, "ci"))
    sprintf("bars = mean %.0f%% confint() interval; diamonds = single-cell truth", 100 * level)
  else
    "bars = mean estimate +/- 1 se(); diamonds = single-cell truth"

  p <- ggplot(d, aes(x = .data$state)) +
    geom_col(aes(y = .data$mean_est), fill = "#4C72B0", colour = "grey20",
             linewidth = 0.25, width = 0.7) +
    scale_x_discrete(labels = function(x) sub("___.*$", "", x)) +
    geom_errorbar(aes(ymin = .data$lo, ymax = .data$hi),
                  width = 0.25, linewidth = 0.4, colour = "grey15", na.rm = TRUE) +
    geom_point(aes(y = .data$mean_truth, shape = "single-cell truth"),
               colour = "firebrick", size = 2.1) +
    coord_flip() +
    # free_y so each lineage shows only its own states; 26 in one column is
    # unreadable and the CD4/CD8 split is the natural grouping anyway
    facet_wrap(~ panel, scales = "free_y", ncol = 2) +
    scale_shape_manual(values = c("single-cell truth" = 18), name = NULL) +
    labs(x = NULL, y = "cell-type proportion (%)",
         title = "COMPASS estimates with cellGeometry uncertainty",
         subtitle = sub) +
    theme_bench() + theme(axis.text.x = element_text(angle = 0, hjust = 0.5))

  .save(p, file, width, height, dpi)
}

#' Estimate vs truth, one panel per method, with the identity line.
plot_scatter <- function(tidy_tbl, file = NULL, width = 9, height = 6, dpi = 300) {
  d <- tidy_tbl |> dplyr::mutate(method = .order_methods(.data$method))
  p <- ggplot(d, aes(x = .data$obs, y = .data$pred)) +
    geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey50") +
    geom_point(aes(colour = .data$resolution), alpha = 0.55, size = 1.2) +
    facet_wrap(~ method) +
    scale_colour_brewer(palette = "Dark2", name = NULL) +
    labs(x = "single-cell proportion (%)", y = "deconvolution estimate (%)",
         title = "Estimated vs true cell-type proportions",
         subtitle = "dashed line is y = x; points are state x sample") +
    theme_bench() + theme(axis.text.x = element_text(angle = 0, hjust = 0.5))

  .save(p, file, width, height, dpi)
}

#' reorder() within facets: a state name can occur under two resolutions, so
#' order by (state, panel) and strip the panel suffix when labelling.
tidytext_reorder <- function(x, by, within) {
  stats::reorder(paste(x, within, sep = "___"), by)
}

.save <- function(p, file, width, height, dpi) {
  if (!is.null(file)) {
    dir.create(dirname(file), showWarnings = FALSE, recursive = TRUE)
    ggsave(file, plot = p, width = width, height = height, dpi = dpi)
    say("figure -> ", file)
  }
  p
}
