# ---------------------------------------------------------------------------
# 50_figures.R -- shared helpers for the benchmark figure scripts
#
# The figure scripts (scripts/figures/benchmark<N>_*.R) read only the tables a
# test has already published (scores.csv, state_estimates.csv.gz, factors.csv,
# realism_pathways.csv, realism_nn.csv.gz, test.json), never the bundle, so a
# figure can be redrawn without rerunning the pipeline:
#   compass study figures study.yml [--only <test>] [--benchmark <N>]
# Named 50_* on purpose: the scoring steps' code hash covers lib/4*.R only, so
# editing a figure never reruns a score under -resume.
#
# Style (the thesis house style): framed panels (theme_bw) with grey strip
# headers, one fixed colour per method / arm across every figure, a median bar
# (Benchmarks 1-2) or a box plot (Benchmarks 3-5) per group with each held-out
# unit drawn on top and the median printed, a
# title and a subtitle that says what the marks are. At least 7.2 in (page) wide, and
# wider when the panels need it (fig_layout), up to FIG_MAX_WIDTH. Saved as SVG (svglite: editable text; else Cairo, text as outlines).
# ---------------------------------------------------------------------------

FIG_WIDTH <- 7.2
FIG_MAX_WIDTH <- 14   # more panels than fit in this go on further rows

#' Figure width for ncol panels side by side: room for `bars` bars each, and for a panel
#' title or header of `chars` characters.
fig_panel_width <- function(bars, chars = 0) max(0.5 + 0.42 * bars, 0.3 + 0.085 * chars)
fig_width <- function(ncol, bars, chars = 0) max(FIG_WIDTH, 0.6 + ncol * fig_panel_width(bars, chars))

#' Columns, rows and width for n panels of `bars` bars each, at most FIG_MAX_WIDTH wide.
#' by: size of the last facet variable; columns are a multiple of it where that fills
#'     every row, so its levels line up down the page.
#' pair: two metrics are drawn; beside = TRUE when both fit side by side on several rows.
fig_layout <- function(n, bars, by = 1, pair = FALSE, chars = 0) {
  most <- min(n, max(1, floor((FIG_MAX_WIDTH - 0.6) / fig_panel_width(bars, chars))))
  nc <- ceiling(n / ceiling(n / most))                    # rows as even as possible
  if (by > 1) {
    m <- by * seq_len(floor(most / by)); m <- m[n %% m == 0]
    if (length(m)) nc <- max(m)
  }
  nr <- ceiling(n / nc)
  beside <- pair && nr > 1 && fig_width(2 * nc, bars, chars) <= FIG_MAX_WIDTH
  list(ncol = nc, nrow = nr, beside = beside, width = fig_width(if (beside) 2 * nc else nc, bars, chars))
}

# one colour per method / arm / version, the same in every figure (Okabe-Ito)
FIG_COLOURS <- c(
  # deconvolution methods
  cellGeometry = "#0072B2", music_weighted = "#009E73", music_unweighted = "#56B4E9",
  bisque = "#E69F00", bayesprism = "#CC79A7", hspe = "#D55E00", cibersortx = "#7F7F7F",
  # sampling arms and generative tools
  real_split = "#A6A6A6", oracle = "#009E73", deconv_weighted = "#0072B2", deconv = "#56B4E9",
  naive = "#E69F00", scsemiprofiler = "#CC79A7", bulk2space = "#D55E00",
  # calibration versions, bulk targets, truths
  uncorrected = "#A6A6A6", in_sample = "#56B4E9", rotated = "#0072B2",
  bulk = "#0072B2", pseudobulk = "#E69F00", single_cell = "#A6A6A6",
  # cortex library types: poly-A blues to green, ribo-depleted reds to purple
  polyA_bulk = "#0072B2", polyA_cyto = "#56B4E9", polyA_nuc = "#009E73",
  ribo_bulk = "#D55E00", ribo_cyto = "#CC79A7", ribo_nuc = "#882255"
)
FIG_SPARE <- c("#F0E442", "#882255", "#44AA99", "#332288", "#999933", "#AA4499")

#' Colours for a set of levels: fixed ones where known, spare ones for the rest.
fig_colours <- function(lv) {
  lv <- as.character(lv)
  out <- FIG_COLOURS[lv]
  miss <- is.na(out)
  out[miss] <- rep(FIG_SPARE, length.out = sum(miss))
  stats::setNames(unname(out), lv)
}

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

#' Groups in plotting order: the ceiling first, then the given lead, then the rest.
fig_levels <- function(a, lead = c("real_split", "oracle", "deconv_weighted", "deconv", "naive")) {
  lead <- intersect(lead, a)
  c(lead, sort(setdiff(a, lead)))
}
fig_label <- function(a) {
  a <- as.character(a)
  ifelse(a == "real_split", "real ceiling", ifelse(a == "in_sample", "in-sample", gsub("_", " ", a)))
}

#' Number labels: two significant figures; a third only where a value would otherwise
#' print the same as a different value beside it.
fig_num <- function(x, max_digits = 3) {
  fmt <- function(v, d) trimws(sub("\\.$", "", formatC(signif(v, d), digits = d, format = "fg", flag = "#")))
  ux <- unique(x[is.finite(x)])
  vapply(x, function(v) {
    if (!is.finite(v)) return(NA_character_)
    others <- ux[abs(ux - v) > 1e-12 * max(1, abs(v))]
    d <- 2
    while (d < max_digits && length(others) && any(fmt(others, d) == fmt(v, d))) d <- d + 1
    fmt(v, d)
  }, character(1))
}

fig_theme <- function(base = 10) {
  ggplot2::theme_bw(base_size = base) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(size = base, hjust = 0),
      plot.subtitle = ggplot2::element_text(size = base - 1.5, colour = "grey30", hjust = 0),
      strip.background = ggplot2::element_rect(fill = "grey92", colour = "grey30"),
      strip.text = ggplot2::element_text(size = base - 1, face = "bold"),
      axis.text = ggplot2::element_text(size = base - 1.5, colour = "grey20"),
      axis.title = ggplot2::element_text(size = base - 1),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_line(colour = "grey90", linewidth = 0.3),
      legend.position = "top", legend.title = ggplot2::element_blank(),
      legend.text = ggplot2::element_text(size = base - 1.5),
      plot.caption = ggplot2::element_text(size = base - 2, colour = "grey30", hjust = 0)
    )
}

#' One metric by group: a median bar per group (value printed), each held-out unit
#' as an open circle spread evenly across the bar, n.d. where a group has no value.
#' d: one row per unit x group [x facet]; x must be a factor.
fig_bars <- function(d, metric, title, x = "arm", facet = NULL, lines = FALSE, ncol = NULL) {
  d <- d[is.finite(d[[metric]]), , drop = FALSE]
  if (!nrow(d)) return(NULL)
  d$.x <- droplevels(d[[x]])
  grp <- c(facet, ".x")
  d <- d |> dplyr::group_by(dplyr::across(dplyr::all_of(grp))) |>
    dplyr::mutate(xo = as.numeric(.x) + if (dplyr::n() > 1) seq(-0.22, 0.22, length.out = dplyr::n())[rank(.data[[metric]], ties.method = "first")] else 0) |>
    dplyr::ungroup()
  med <- d |> dplyr::group_by(dplyr::across(dplyr::all_of(grp))) |>
    dplyr::summarise(m = stats::median(.data[[metric]]), hi = max(.data[[metric]]), lo = min(.data[[metric]]), .groups = "drop") |>
    dplyr::mutate(lab = fig_num(m), ly = ifelse(m >= 0, pmax(m, hi), pmin(m, lo)), vj = ifelse(m >= 0, -0.6, 1.6))
  cols <- fig_colours(levels(d$.x))
  g <- ggplot2::ggplot() +
    ggplot2::geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.3) +
    ggplot2::geom_col(data = med, ggplot2::aes(.x, m, fill = .x), width = 0.7, colour = "grey25", linewidth = 0.3, alpha = 0.9)
  if (lines) g <- g + ggplot2::geom_line(data = d, ggplot2::aes(as.numeric(.x), .data[[metric]], group = unit), colour = "grey55", linewidth = 0.3)
  g <- g +
    ggplot2::geom_point(data = d, ggplot2::aes(if (lines) as.numeric(.x) else xo, .data[[metric]]),
                        shape = 21, fill = "white", colour = "grey10", size = 1.5, stroke = 0.45) +
    ggplot2::geom_text(data = med, ggplot2::aes(.x, ly, label = lab, vjust = vj), size = if (nlevels(d$.x) > 4) 2.5 else 2.9, colour = "grey10") +
    ggplot2::scale_fill_manual(values = cols, guide = "none") +
    ggplot2::scale_x_discrete(labels = fig_label, drop = FALSE) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(if (any(med$m < 0)) 0.16 else 0.06, 0.16))) +
    ggplot2::labs(x = NULL, y = NULL, title = title) +
    fig_theme() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = if (nlevels(d$.x) > 3) 35 else 0, hjust = if (nlevels(d$.x) > 3) 1 else 0.5))
  # a group with no value in a panel is marked n.d., so an empty slot never reads as zero
  nd <- tidyr::expand_grid(dplyr::distinct(d[facet]), .x = factor(levels(d$.x), levels = levels(d$.x))) |>
    dplyr::anti_join(dplyr::distinct(d[grp]), by = grp)
  if (nrow(nd)) g <- g + ggplot2::geom_text(data = nd, ggplot2::aes(.x, 0), label = "n.d.", size = 2.9, colour = "grey45", vjust = -0.5)
  if (length(facet)) g <- g + ggplot2::facet_wrap(stats::as.formula(paste("~", paste(facet, collapse = " + "))), ncol = ncol, nrow = if (is.null(ncol)) 1,
                                                 labeller = ggplot2::labeller(.multi_line = FALSE, .default = function(x) gsub("_", " ", x)))
  g
}

#' R2 and RMSE by method, one panel per facet level: the Benchmark 1 and known-truth layout.
fig_score_pair <- function(sc, facet, file, ...) {
  n <- if (length(facet)) nrow(dplyr::distinct(sc[facet])) else 1
  l <- fig_layout(n, nlevels(droplevels(sc$method)), by = if (length(facet) > 1) length(unique(sc[[facet[length(facet)]]])) else 1, pair = TRUE,
                  chars = if (length(facet)) max(nchar(do.call(paste, c(lapply(facet, function(k) as.character(sc[[k]])), sep = ", ")))) else 0)
  fig_save(list(fig_bars(sc, "r2", "R\u00b2 against the truth (higher = better)", x = "method", facet = facet, ncol = l$ncol),
                fig_bars(sc, "rmse_pp", "RMSE, percentage points (lower = better)", x = "method", facet = facet, ncol = l$ncol)),
           file, ncol = if (l$beside) 2 else 1, width = l$width, height = 1.3 + (if (l$beside) 1 else 2) * (0.5 + 2.1 * l$nrow), ...)
}

#' One metric by group as box plots, each held-out unit on top and the median printed.
#' Same arguments as fig_bars; the axis does not start at zero, so small differences show.
#' Box plots and not violins: with 10-18 units a violin's shape is mostly its smoothing.
fig_boxes <- function(d, metric, title, x = "arm", facet = NULL, ncol = NULL) {
  d <- d[is.finite(d[[metric]]), , drop = FALSE]
  if (!nrow(d)) return(NULL)
  d$.x <- droplevels(d[[x]]); d$.y <- d[[metric]]
  grp <- c(facet, ".x")
  med <- d |> dplyr::group_by(dplyr::across(dplyr::all_of(grp))) |>
    dplyr::summarise(m = stats::median(.y), hi = max(.y), .groups = "drop") |> dplyr::mutate(lab = fig_num(m))
  lv <- levels(d$.x)
  g <- ggplot2::ggplot(d, ggplot2::aes(.x, .y)) +
    ggplot2::geom_boxplot(ggplot2::aes(fill = .x), width = 0.68, colour = "grey25", linewidth = 0.35, alpha = 0.8, outlier.shape = NA) +
    ggplot2::geom_point(position = ggplot2::position_jitter(width = 0.15, height = 0, seed = 1),
                        shape = 21, fill = "white", colour = "grey10", size = 1.4, stroke = 0.4) +
    ggplot2::geom_text(data = med, ggplot2::aes(.x, hi, label = lab), vjust = -0.8, size = if (length(lv) > 4) 2.5 else 2.9, colour = "grey10") +
    ggplot2::scale_fill_manual(values = fig_colours(lv), guide = "none") +
    ggplot2::scale_x_discrete(labels = fig_label, drop = FALSE) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.06, 0.16))) +
    ggplot2::labs(x = NULL, y = NULL, title = title) +
    fig_theme() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = if (length(lv) > 3) 35 else 0, hjust = if (length(lv) > 3) 1 else 0.5))
  nd <- tidyr::expand_grid(dplyr::distinct(d[facet]), .x = factor(lv, levels = lv)) |>
    dplyr::anti_join(dplyr::distinct(d[grp]), by = grp)
  if (nrow(nd)) g <- g + ggplot2::geom_text(data = nd, ggplot2::aes(.x, -Inf), label = "n.d.", size = 2.9, colour = "grey45", vjust = -0.6)
  if (length(facet)) g <- g + ggplot2::facet_wrap(stats::as.formula(paste("~", paste(facet, collapse = " + "))), ncol = ncol, nrow = if (is.null(ncol)) 1)
  g
}
fig_box_subtitle <- function(n, extra = NULL) {
  paste0("Line = median over ", n, " held-out unit", if (n == 1) "" else "s", " (value printed); box = middle half; whiskers reach up to 1.5 box lengths; circles = each unit",
         if (!is.null(extra)) paste0(". ", extra) else "")
}

#' The subtitle every bar figure shares.
fig_bar_subtitle <- function(n, extra = NULL) {
  paste0("Bars = median over ", n, " held-out unit", if (n == 1) "" else "s", " (value printed); circles = each unit",
         if (!is.null(extra)) paste0(". ", extra) else "")
}

#' Wrap a caption for the page width.
fig_wrap <- function(x, width = 120) paste(strwrap(x, width), collapse = "\n")

#' Panels -> one lettered figure. format: "svg" (default) or "png" (quick look).
fig_save <- function(panels, file, title = NULL, subtitle = NULL, caption = NULL, ncol = NULL, design = NULL,
                     width = FIG_WIDTH, height = 5, format = "svg", guides = NULL, legend = "right") {
  panels <- Filter(Negate(is.null), panels)
  if (!length(panels)) {
    say("figures: nothing to draw for ", basename(file))
    return(invisible(NULL))
  }
  f <- (if (is.null(design)) patchwork::wrap_plots(panels, ncol = ncol, guides = guides) else
          patchwork::wrap_plots(panels, design = design, guides = guides)) +
    patchwork::plot_annotation(title = title, subtitle = subtitle, caption = caption,
                               tag_levels = if (length(panels) > 1) "a" else list(""),
                               theme = ggplot2::theme(legend.position = legend,   # of a legend shared by the panels
                                                      plot.title = ggplot2::element_text(size = 11.5),
                                                      plot.subtitle = ggplot2::element_text(size = 9, colour = "grey30"),
                                                      plot.caption = ggplot2::element_text(size = 8, colour = "grey30", hjust = 0))) &
    ggplot2::theme(plot.tag = ggplot2::element_text(size = 11, face = "bold"))
  fig_write(f, file, width, height, format)
}

#' Save one plot (any ggplot or patchwork) as SVG or PNG; returns the path.
fig_write <- function(p, file, width, height, format = "svg") {
  file <- paste0(sub("\\.(svg|png)$", "", file), ".", format)
  if (format == "svg") {
    if (requireNamespace("svglite", quietly = TRUE)) {
      ggplot2::ggsave(file, p, width = width, height = height, device = svglite::svglite)
    } else {
      ggplot2::ggsave(file, p, width = width, height = height, device = grDevices::svg)
      say("figures: svglite not installed; ", basename(file), " written with Cairo (text as outlines)")
    }
  } else {
    ggplot2::ggsave(file, p, width = width, height = height, dpi = 200)
  }
  say("figure -> ", file)
  invisible(file)
}
