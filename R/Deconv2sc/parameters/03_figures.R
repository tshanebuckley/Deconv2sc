# Cosine-similarity figures and table for the TCM / Context / TME signatures,
# for every resolution that has results.
#
# Run after 01 and 02. For each resolution in `resolutions` below it looks for
#   <proj.dir>/outputs/<resolution>/{tcm,context,tme}/deconv.rds
# and skips whatever is missing, so it works with depth1 alone and picks up
# depth2 once you have run 01 and 02 with resolution = "depth2_label".
#
# Writes
#   outputs/<resolution>/results/
#       <atlas>_verbose.png          clustered heatmap per atlas
#       stacked.png                  TCM / Context / TME stacked vertically
#       cs_offdiag.csv               the table below, this resolution only
#   outputs/results/
#       stacked_depth1_label_depth2_label.png   the stacked columns side by side
#       cs_offdiag.csv                           the table, all resolutions
#
# All figures share one colour scale (blue -> red, starting at 0) so every
# panel is comparable, and each image is sized from its number of cell types
# so labels do not collide.
#
# TABLE. cos_similarity() returns a symmetric K x K matrix with 1 on the
# diagonal. Each pair of cell types is counted once: the sum is over the strict
# upper triangle, K(K-1)/2 entries. That sum grows roughly with K^2, so it is
# not comparable between settings with different numbers of cell types (TME
# adds types; depth2 has more than depth1). mean_offdiag = sum / pairs is the
# comparable number: the average similarity of a pair of cell types, i.e. how
# hard the signature is to separate. Lower is better.

source("setup.R")

resolutions <- c("depth1_label", "depth2_label")
atlases     <- c("TCM" = "tcm", "TCM + Context" = "context", "TCM + Context + TME" = "tme")
base.out    <- paste0(proj.dir, "/outputs")

# sizing: inches per heatmap cell, and per character of a label
CELL_IN   <- 0.17
NAME_FONT <- 7

# -- load -------------------------------------------------------------------
load_cs <- function(res) {
  out <- list()
  for (nm in names(atlases)) {
    f <- file.path(base.out, res, atlases[[nm]], "deconv.rds")
    if (file.exists(f)) out[[nm]] <- cos_similarity(readRDS(f))
    else message("[", res, "] no ", nm, " results (", f, ") -- skipped")
  }
  out
}
cs_by_res <- Filter(length, setNames(lapply(resolutions, load_cs), resolutions))
if (!length(cs_by_res)) stop("no deconv.rds found under ", base.out)

# one colour scale for every figure: blue at 0, red at the largest similarity
# (excluding the diagonal, which is always 1 and would otherwise set the top)
offdiag_max <- max(unlist(lapply(cs_by_res, function(l) lapply(l, function(m) {
  m[upper.tri(m)]
}))), na.rm = TRUE)
if (min(unlist(cs_by_res), na.rm = TRUE) < 0)
  warning("some similarities are below 0; they are drawn in the lowest colour")
col_fun <- colorRamp2(c(0, offdiag_max / 2, offdiag_max), c("blue", "#EEEEEE", "red"))

# -- table --------------------------------------------------------------------
cs_offdiag_table <- function(cs_list, res) {
  do.call(rbind, lapply(names(cs_list), function(nm) {
    m <- cs_list[[nm]]
    v <- m[upper.tri(m)]
    data.frame(resolution = res, atlas = nm, n_cell_types = nrow(m),
               n_pairs = length(v), sum_offdiag = sum(v, na.rm = TRUE),
               mean_offdiag = mean(v, na.rm = TRUE), max_offdiag = max(v, na.rm = TRUE))
  }))
}

# -- heatmaps -----------------------------------------------------------------
#' @param body_in  NULL: each cell is CELL_IN inches, so size follows the
#'   number of cell types. A number: every heatmap body is body_in x body_in
#'   inches whatever its cell count (the comparison figure).
#' @param show_names cell-type row/column labels
#' @param title_pt   font size of the row/column titles and the legend
make_cs_heatmaps <- function(cs_list, col_fun,
                             show_row_title = TRUE,
                             show_legend = TRUE,
                             column_title = NULL,
                             pad_rows = TRUE,
                             na_col = "black",
                             body_in = NULL,
                             show_names = TRUE,
                             title_pt = 13) {
  stopifnot(is.list(cs_list), length(cs_list) > 0)
  all_cols <- unique(unlist(lapply(cs_list, colnames)))

  pad_matrix <- function(m) {
    out_rows <- if (pad_rows) all_cols else rownames(m)
    out <- matrix(NA_real_, nrow = length(out_rows), ncol = length(all_cols),
                  dimnames = list(out_rows, all_cols))
    r <- intersect(rownames(m), out_rows)
    c <- intersect(colnames(m), all_cols)
    out[r, c] <- m[r, c, drop = FALSE]
    out
  }

  # fixed cell size -> the image size follows from the number of cell types
  body <- function(mat) if (is.null(body_in))
    list(width = unit(ncol(mat) * CELL_IN, "in"), height = unit(nrow(mat) * CELL_IN, "in"))
    else list(width = unit(body_in, "in"), height = unit(body_in, "in"))
  name_gp  <- gpar(fontsize = NAME_FONT)
  title_gp <- gpar(fontsize = title_pt)
  legend   <- list(title = "cosine\nsimilarity",
                   title_gp = gpar(fontsize = title_pt * 0.8, fontface = "bold"),
                   labels_gp = gpar(fontsize = title_pt * 0.7),
                   legend_height = unit(if (is.null(body_in)) 3 else body_in / 3, "in"),
                   grid_width = unit(title_pt / 40, "in"))

  build <- function(mat, nm, show_col_names, show_legend, row_title = NULL,
                    column_title = NULL) {
    b <- body(mat)
    Heatmap(mat, name = nm, col = col_fun, na_col = na_col,
            cluster_rows = FALSE, cluster_columns = FALSE,
            show_row_names = show_names, row_names_side = "left", row_names_gp = name_gp,
            show_column_names = show_names && show_col_names, column_names_gp = name_gp,
            row_title = row_title, column_title = column_title,
            row_title_gp = title_gp, column_title_gp = title_gp,
            show_heatmap_legend = show_legend, heatmap_legend_param = legend,
            width = b$width, height = b$height)
  }
  build_verbose <- function(mat, nm) {
    b <- body(mat)
    Heatmap(mat, name = nm, col = col_fun, na_col = na_col,
            cluster_rows = TRUE, cluster_columns = TRUE,
            show_row_names = TRUE, show_column_names = TRUE,
            row_names_gp = name_gp, column_names_gp = name_gp,
            row_title = nm, column_title = nm,
            heatmap_legend_param = legend,
            width = b$width, height = b$height)
  }

  nms <- names(cs_list); n <- length(nms)
  verbose <- setNames(lapply(nms, function(nm) build_verbose(cs_list[[nm]], nm)), nms)
  # legend titles must be unique within a list, so name panels by position
  stacked <- Reduce(`%v%`, lapply(seq_len(n), function(i) {
    build(pad_matrix(cs_list[[nms[i]]]), paste0("cs", i),
          show_col_names = (i == n),
          show_legend    = show_legend && i == 1,
          row_title      = if (show_row_title) nms[i] else NULL,
          column_title   = if (i == 1) column_title else NULL)
  }))
  list(verbose = verbose, stacked = stacked, columns = all_cols)
}

# -- saving, sized from the drawn heatmap ------------------------------------
# With absolute body sizes, ComplexHeatmap can report the full size of a drawn
# heatmap, labels and legends included. Draw once off-screen to measure it.
measure <- function(ht, ...) {
  pdf(NULL); on.exit(dev.off())
  d <- draw(ht, ...)
  c(w = convertWidth(ComplexHeatmap:::width(d),  "in", valueOnly = TRUE),
    h = convertHeight(ComplexHeatmap:::height(d), "in", valueOnly = TRUE))
}
save_ht <- function(ht, file, dpi = 300, pad = 0.4, ...) {
  s <- measure(ht, ...)
  png(file, width = s[["w"]] + pad, height = s[["h"]] + pad, units = "in", res = dpi)
  on.exit(dev.off())
  draw(ht, ...)
  message("wrote ", file, sprintf(" (%.1f x %.1f in)", s[["w"]] + pad, s[["h"]] + pad))
}

GAP <- unit(4, "mm")
per_res <- list(); tables <- list()
for (res in names(cs_by_res)) {
  dir <- file.path(base.out, res, "results")
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  hm <- make_cs_heatmaps(cs_by_res[[res]], col_fun, show_row_title = TRUE)
  for (nm in names(hm$verbose))
    save_ht(hm$verbose[[nm]], file.path(dir, paste0(gsub("[^A-Za-z0-9_-]+", "_", nm), "_verbose.png")))
  save_ht(hm$stacked, file.path(dir, "stacked.png"), ht_gap = GAP)
  per_res[[res]] <- hm
  tables[[res]] <- cs_offdiag_table(cs_by_res[[res]], res)
  write.csv(tables[[res]], file.path(dir, "cs_offdiag.csv"), row.names = FALSE)
}

# -- the table, all resolutions -------------------------------------------------
all_dir <- file.path(base.out, "results")
dir.create(all_dir, showWarnings = FALSE, recursive = TRUE)
cs_tbl <- do.call(rbind, tables)
write.csv(cs_tbl, file.path(all_dir, "cs_offdiag.csv"), row.names = FALSE)
print(cs_tbl, row.names = FALSE, digits = 4)

# -- depth1 | depth2, side by side ------------------------------------------------
# A visual comparison, so every heatmap body is drawn at the size of the
# largest one (most cell types), cell-type labels are dropped, and the titles
# and legend are scaled to that size. The two columns cannot be one
# ComplexHeatmap list (different cell types, so rows do not align); each is
# drawn into its own viewport. Row titles (TCM / Context / TME) appear once, on
# the left column; the legend once, on the right.
if (length(per_res) >= 2) {
  res_pair <- names(per_res)[1:2]
  body_in  <- max(vapply(per_res[res_pair], function(h) length(h$columns), 1)) * CELL_IN
  title_pt <- max(16, round(body_in * 4))   # readable once the figure is shrunk onto a slide
  cmp <- function(res, left) make_cs_heatmaps(
    cs_by_res[[res]], col_fun, show_row_title = left, show_legend = !left,
    column_title = res, body_in = body_in, show_names = FALSE, title_pt = title_pt)$stacked
  cols <- list(cmp(res_pair[1], TRUE), cmp(res_pair[2], FALSE))
  GAP_CMP <- unit(body_in / 20, "in")
  sz <- lapply(cols, measure, ht_gap = GAP_CMP)
  w  <- vapply(sz, `[[`, numeric(1), "w"); h <- max(vapply(sz, `[[`, numeric(1), "h"))
  gap_in <- 0.3; pad <- 0.4
  f <- file.path(all_dir, sprintf("stacked_%s_%s.png", res_pair[1], res_pair[2]))
  png(f, width = sum(w) + gap_in + pad, height = h + pad, units = "in", res = 300)
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(1, 3,
    widths = unit(c(w[1], gap_in, w[2]), "in"), heights = unit(h, "in"))))
  for (i in 1:2) {
    pushViewport(viewport(layout.pos.row = 1, layout.pos.col = c(1, 3)[i]))
    # top-align: the shorter column (fewer cell types) starts level with the other
    pushViewport(viewport(y = unit(1, "npc"), height = unit(sz[[i]][["h"]], "in"), just = "top"))
    draw(cols[[i]], ht_gap = GAP_CMP, newpage = FALSE)
    upViewport(2)
  }
  dev.off()
  message("wrote ", f, sprintf(" (%.1f x %.1f in)", sum(w) + gap_in + pad, h + pad))
} else {
  message("only ", names(per_res), " has results -- the side-by-side figure needs two resolutions")
}
