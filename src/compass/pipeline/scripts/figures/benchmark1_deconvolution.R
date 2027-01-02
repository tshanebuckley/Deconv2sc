#!/usr/bin/env Rscript
# benchmark1_deconvolution.R -- Benchmark 1: bulk deconvolution against held-out truth
#   Rscript benchmark1_deconvolution.R --test-dir <dir> [--out dir] [--format svg|png] [--method <name>]
# Reads scores.csv (one row per unit x level x reference x target x method; a unit's
# value is the median over its reference draws) and state_estimates.csv.gz (each
# sample's estimate and its unit's single-cell proportion, per state).
# Writes
#   figure_benchmark1         R2 and RMSE by method, one panel per bulk target
#   figure_benchmark1_states  per-state R2 and RMSE for one method (--method; default
#                             the test's base method), pooled over every unit's samples
#   figure_benchmark1_scatter estimate vs single-cell proportion, one panel per method
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "_figures.R"))

sc <- fig_read(TEST_DIR, "scores.csv")
if (is.null(sc) || !nrow(sc)) stop("benchmark1: no scores.csv in ", TEST_DIR)
base <- getarg("--method", TEST$base %||% "cellGeometry")
sc$method <- factor(sc$method, levels = fig_levels(unique(sc$method), lead = base))
sc$rmse_pp <- 100 * sc$rmse
facet <- Filter(function(k) k %in% names(sc) && length(unique(sc[[k]])) > 1, c("level", "reference", "target"))
nu <- length(unique(sc$unit))
cap <- fig_wrap(paste0(TEST$id, " (", TEST$dataset, "). Each unit's value is the median over its reference draws. ",
                       "n.d. = method not run for that target. RMSE in percentage points of cell-type proportion."))

fig_score_pair(sc, facet, file.path(OUT_DIR, "figure_benchmark1"), title = "Deconvolution accuracy against single-cell cell-type proportions",
         subtitle = fig_bar_subtitle(nu), caption = cap, format = FORMAT)

se <- fig_read(TEST_DIR, "state_estimates.csv.gz")
if (!is.null(se) && nrow(se)) {
  # one level and reference: the first in the scores (the held-out reference when present)
  lv <- unique(sc$level)[1]; rf <- if ("heldout" %in% sc$reference) "heldout" else unique(sc$reference)[1]
  se <- dplyr::filter(se, level == lv, reference == rf)
  tg_cols <- fig_colours(sort(unique(se$target)))

  # per state, pooled over every unit's samples
  m <- if (base %in% se$method) base else unique(se$method)[1]
  st <- se |> dplyr::filter(method == m) |> dplyr::group_by(target, state) |>
    dplyr::summarise(r2 = 1 - sum((est - truth)^2) / max(sum((truth - mean(truth))^2), 1e-12),
                     rmse = 100 * sqrt(mean((est - truth)^2)), .groups = "drop")
  ord <- st |> dplyr::group_by(state) |> dplyr::summarise(r = mean(r2)) |> dplyr::arrange(r)
  st$state <- factor(st$state, levels = ord$state)
  tg <- sort(unique(st$target)); spread <- min(0.38, 0.09 * length(tg))   # the targets share each state's row evenly
  off <- if (length(tg) > 1) seq(spread, -spread, length.out = length(tg)) else 0
  st$y <- as.numeric(st$state) + off[match(st$target, tg)]
  lolli <- function(v, title, floor = -Inf) {
    st$lab <- fig_num(st[[v]]); st$xv <- pmax(st[[v]], floor); st$cut <- st[[v]] < floor
    ggplot(st, aes(x = xv, y = y, colour = target)) +
      geom_vline(xintercept = 0, colour = "grey40", linewidth = 0.3) +
      geom_segment(aes(x = 0, xend = xv, yend = y), linewidth = 0.6) +
      geom_point(aes(shape = cut), size = 2, show.legend = FALSE) +
      scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 60)) +
      geom_text(aes(label = lab, hjust = ifelse(xv >= 0, -0.35, 1.35)), size = 2.7, colour = "grey15", show.legend = FALSE) +
      scale_colour_manual(values = tg_cols, labels = fig_label) +
      scale_y_continuous(breaks = seq_along(levels(st$state)), labels = levels(st$state), expand = expansion(add = 0.6)) +
      scale_x_continuous(expand = expansion(mult = c(if (!any(st$xv < 0)) 0.02 else 0.3, 0.3))) +
      labs(x = NULL, y = NULL, title = title) + guides(colour = guide_legend(nrow = 1)) + fig_theme() +
      theme(panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.3), panel.grid.major.y = element_line(colour = "grey94", linewidth = 0.3))
  }
  ns <- nlevels(st$state)
  fig_save(list(lolli("r2", "R\u00b2 (higher = better)", floor = -1), lolli("rmse", "RMSE, percentage points (lower = better)")),
           file.path(OUT_DIR, "figure_benchmark1_states"), title = paste0("Per-state deconvolution accuracy, ", m),
           subtitle = paste0("Each state scored over every sample of the ", length(unique(se$unit)), " held-out units; states ordered by R\u00b2"),
           caption = fig_wrap(paste0(TEST$id, "; level ", lv, ", ", rf, " reference. R\u00b2 below -1 is drawn at -1 (<) with its value printed; ",
                            "a state whose true proportion barely varies across samples gets a very negative R\u00b2.")), ncol = 2, guides = "collect", legend = "top",
           width = if (length(tg) > 2) 10 else 8.4, height = min(14, 1.6 + 0.3 * ns * max(1, length(tg) * 0.6)), format = FORMAT)

  # estimate vs single-cell proportion
  se$method <- factor(se$method, levels = fig_levels(unique(se$method), lead = base))
  nm <- nlevels(se$method)
  lim <- c(0, 100 * max(c(se$est, se$truth), na.rm = TRUE))
  gs <- ggplot(se, aes(100 * truth, 100 * est, colour = target)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey45") +
    geom_point(size = 1.1, alpha = 0.6) + guides(colour = guide_legend(nrow = 1)) +
    facet_wrap(~ method, ncol = min(3, nm), labeller = as_labeller(fig_label)) +
    scale_colour_manual(values = tg_cols, labels = fig_label) +
    coord_cartesian(xlim = lim, ylim = lim) +
    labs(x = "single-cell proportion (%)", y = "deconvolution estimate (%)") + fig_theme() +
    theme(panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.3))
  fig_save(list(gs), file.path(OUT_DIR, "figure_benchmark1_scatter"), title = "Estimated vs true cell-type proportions",
           subtitle = "Dashed line is y = x; points are state x sample", caption = paste0(TEST$id, "; level ", lv, ", ", rf, " reference."),
           width = if (nm > 2) 9 else FIG_WIDTH, height = 1.4 + 2.9 * ceiling(nm / 3), format = FORMAT)
}
