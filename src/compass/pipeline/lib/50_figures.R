# ---------------------------------------------------------------------------
# 50_figures.R -- shared helpers for the benchmark figure scripts
#
# The figure scripts (scripts/figures/benchmark<N>_*.R) read only the tables a
# test has already published (scores.csv, realism_pathways.csv,
# realism_nn.csv.gz, test.json) and never the bundle, so a figure can be
# redrawn without rerunning the pipeline:
#   compass study figures study.yml [--only <test>] [--benchmark <N>]
# This file is named 50_* on purpose: the scoring steps' code hash covers
# lib/4*.R only, so editing a figure never reruns a score under -resume.
# ---------------------------------------------------------------------------

#' The test folder's description, written by the scoring step.
fig_test <- function(test_dir) {
  f <- file.path(test_dir, "test.json")
  if (!file.exists(f)) stop("figures: no test.json in ", test_dir, " -- rerun the test's scoring step")
  jsonlite::read_json(f, simplifyVector = TRUE)
}

#' Read a table from the test folder; NULL when it is not there.
fig_read <- function(test_dir, file) {
  f <- file.path(test_dir, file)
  if (!file.exists(f)) return(NULL)
  readr::read_csv(f, show_col_types = FALSE, col_types = readr::cols(unit = "c"))
}

#' Arms (or methods) in plotting order: the ceiling first, then the given lead, then the rest.
fig_levels <- function(a, lead = c("real_split", "oracle", "deconv_weighted", "deconv", "naive")) {
  lead <- intersect(lead, a)
  c(lead, sort(setdiff(a, lead)))
}
fig_label <- function(a) ifelse(a == "real_split", "real vs real\n(ceiling)", gsub("_", " ", a))

#' Caption text wrapped for a 7.2 in page width.
fig_wrap <- function(x, width = 130) paste(strwrap(x, width), collapse = "\n")

#' Base theme for every benchmark figure.
fig_theme <- function() {
  ggplot2::theme_classic(base_size = 9) +
    ggplot2::theme(plot.title = ggplot2::element_text(size = 9, hjust = 0), axis.text = ggplot2::element_text(size = 7),
                   strip.background = ggplot2::element_blank(), strip.text = ggplot2::element_text(size = 8, hjust = 0),
                   legend.text = ggplot2::element_text(size = 7), legend.title = ggplot2::element_text(size = 8),
                   plot.caption = ggplot2::element_text(size = 7, hjust = 0))
}

#' One metric per held-out unit: units spread evenly around each group's slot, median bar.
#' d: one row per unit x group (x); x must be a factor. `grey` marks the reference level.
fig_strip <- function(d, metric, label, x = "arm", facet = NULL, grey = "real_split") {
  d <- d[is.finite(d[[metric]]), , drop = FALSE]
  if (!nrow(d)) return(NULL)
  d$.x <- d[[x]]
  d <- d |> dplyr::group_by(dplyr::across(dplyr::all_of(c(facet, ".x")))) |>
    dplyr::mutate(xo = as.numeric(.x) + if (dplyr::n() > 1) seq(-0.18, 0.18, length.out = dplyr::n())[rank(.data[[metric]], ties.method = "first")] else 0) |>
    dplyr::ungroup()
  med <- d |> dplyr::group_by(dplyr::across(dplyr::all_of(c(facet, ".x")))) |>
    dplyr::summarise(m = stats::median(.data[[metric]]), .groups = "drop")
  g <- ggplot2::ggplot() +
    ggplot2::geom_segment(data = med, ggplot2::aes(x = as.numeric(.x) - 0.3, xend = as.numeric(.x) + 0.3, y = m, yend = m,
                                                   colour = .x %in% grey), linewidth = 0.8) +
    ggplot2::geom_point(data = d, ggplot2::aes(xo, .data[[metric]], colour = .x %in% grey), size = 1.3, alpha = 0.85) +
    ggplot2::scale_colour_manual(values = c(`FALSE` = "#3B3B3B", `TRUE` = "#8C8C8C"), guide = "none") +
    ggplot2::scale_x_continuous(breaks = seq_along(levels(d$.x)), labels = fig_label(levels(d$.x)), expand = ggplot2::expansion(add = 0.5)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.06)) +
    ggplot2::labs(x = NULL, y = NULL, title = label) +
    fig_theme() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 35, hjust = 1),
                   panel.grid.major.y = ggplot2::element_line(colour = "grey92", linewidth = 0.3))
  # a group with no value in a panel is marked n.d., so an empty slot never reads as zero
  nd <- tidyr::expand_grid(dplyr::distinct(d[facet]), .x = factor(levels(d$.x), levels = levels(d$.x))) |>
    dplyr::anti_join(dplyr::distinct(d[c(facet, ".x")]), by = c(facet, ".x"))
  if (nrow(nd)) g <- g + ggplot2::geom_text(data = nd, ggplot2::aes(as.numeric(.x), min(d[[metric]])), label = "n.d.",
                                            size = 2.4, colour = "grey45", vjust = 0)
  if (length(facet)) g <- g + ggplot2::facet_wrap(stats::as.formula(paste("~", paste(facet, collapse = " + "))), nrow = 1)
  g
}

#' Panels -> one lettered figure, saved and reported.
fig_save <- function(panels, file, caption, ncol = NULL, design = NULL, width = 7.2, height = 5.4) {
  panels <- Filter(Negate(is.null), panels)
  if (!length(panels)) {
    say("figures: nothing to draw for ", basename(file))
    return(invisible(NULL))
  }
  f <- (if (is.null(design)) patchwork::wrap_plots(panels, ncol = ncol) else patchwork::wrap_plots(panels, design = design)) +
    patchwork::plot_annotation(tag_levels = if (length(panels) > 1) "a" else list(""), caption = caption,
                               theme = ggplot2::theme(plot.caption = ggplot2::element_text(size = 7, hjust = 0))) &
    ggplot2::theme(plot.tag = ggplot2::element_text(size = 10, face = "bold"))
  ggplot2::ggsave(file, f, width = width, height = height, dpi = 300)
  say("figure -> ", file)
  invisible(file)
}

#' Common caption for per-unit strip figures.
fig_caption <- function(test, d, extra = NULL) {
  fig_wrap(paste0(test$id, ": n = ", length(unique(d$unit)), " held-out units; points = units",
                  if (isTRUE(test$seeds_averaged)) " (mean over seeds)" else "", ", bars = medians.",
                  if (!is.null(extra)) paste0(" ", extra) else ""))
}
