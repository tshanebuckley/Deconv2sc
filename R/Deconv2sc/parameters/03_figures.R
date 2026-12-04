source("setup.R")

make_cs_heatmaps <- function(cs_list,
                            add_row_title = TRUE,
                            col_fun = NULL,
                            cluster_rows = FALSE,
                            cluster_columns = FALSE,
                            column_order = NULL,
                            pad_rows = FALSE,
                            na_col = "black",
                            ...) {
  stopifnot(is.list(cs_list), length(cs_list) > 0)
  if (is.null(names(cs_list))) names(cs_list) <- paste0("v", seq_along(cs_list))
  stopifnot(all(vapply(cs_list, function(m) !is.null(colnames(m)), logical(1))))
  
  # Shared color scale starting at 0
  if (is.null(col_fun)) {
    rng <- range(unlist(lapply(cs_list, range, na.rm = TRUE)))
    if (rng[1] < 0) warning("Some values are below 0; they will be clipped to the lowest color.")
    col_fun <- colorRamp2(c(0, rng[2]), c("white", "red"))
  }
  
  all_cols <- if (!is.null(column_order)) column_order
  else unique(unlist(lapply(cs_list, colnames)))
  
  pad_matrix <- function(m) {
    out_rows <- if (pad_rows) all_cols else rownames(m)
    out <- matrix(NA_real_, nrow = length(out_rows), ncol = length(all_cols),
                  dimnames = list(out_rows, all_cols))
    r <- intersect(rownames(m), out_rows)
    c <- intersect(colnames(m), all_cols)
    out[r, c] <- m[r, c, drop = FALSE]
    out
  }
  
  # Plain panel: no dendrograms, no column title; row title only if supplied
  build <- function(mat, nm, show_col_names, show_legend, row_title = NULL) {
    Heatmap(
      mat,
      name                = nm,
      col                 = col_fun,
      na_col              = na_col,
      cluster_rows        = cluster_rows,
      cluster_columns     = cluster_columns,
      show_row_names      = TRUE,
      row_names_side      = "left",
      show_column_names   = show_col_names,
      row_title           = row_title,
      column_title        = NULL,
      show_heatmap_legend = show_legend,
      ...
    )
  }
  
  # Verbose: clustering, dendrograms, names, and titles
  build_verbose <- function(mat, nm) {
    Heatmap(
      mat,
      name                = nm,
      col                 = col_fun,
      na_col              = na_col,
      cluster_rows        = TRUE,
      cluster_columns     = TRUE,
      show_row_dend       = TRUE,
      show_column_dend    = TRUE,
      show_row_names      = TRUE,
      show_column_names   = TRUE,
      row_title           = nm,
      column_title        = nm,
      show_heatmap_legend = TRUE,
      ...
    )
  }
  
  nms <- names(cs_list)
  n   <- length(nms)
  
  # Basic: original matrices, no titles
  basic <- setNames(
    lapply(nms, function(nm) build(cs_list[[nm]], nm, TRUE, TRUE)),
    nms
  )
  
  verbose <- setNames(
    lapply(nms, function(nm) build_verbose(cs_list[[nm]], nm)),
    nms
  )
  
  # Stacked: basic-style panels on padded matrices
  stacked_parts <- lapply(seq_len(n), function(i) {
    build(pad_matrix(cs_list[[nms[i]]]), nms[i],
          show_col_names = (i == n),
          show_legend    = (i == 1),
          row_title      = if (add_row_title) nms[i] else NULL)
  })
  stacked <- Reduce(`%v%`, stacked_parts)
  
  list(basic = basic, verbose = verbose, stacked = stacked,
       col_fun = col_fun, columns = all_cols)
}

# load the deconv results
tcm = readRDS(
  paste0(
    out.dir, "/tcm/deconv.rds"
  )
)
context = readRDS(
  paste0(
    out.dir, "/context/deconv.rds"
  )
)
tme = readRDS(
  paste0(
    out.dir, "/tme/deconv.rds"
  )
)

# generate the figures
res1 <- make_cs_heatmaps(
  list(
    "TCM" = cos_similarity(tcm),
    "TCM + Context" = cos_similarity(context),
    "TCM + Context + TME" = cos_similarity(tme)
  ),
  add_row_title = TRUE,
  pad_rows = TRUE
)

# TODO: add res2 and stack vertically

# save the figures
save_cs_heatmaps <- function(res, dir = ".", prefix = "",
                             width = 6, height = 6, dpi = 300) {
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  
  make_path <- function(...) {
    parts <- c(prefix, ...)
    file.path(dir, paste0(paste(parts[nzchar(parts)], collapse = "_"), ".png"))
  }
  
  save_png <- function(obj, file, h, ...) {
    png(file, width = width, height = h, units = "in", res = dpi)
    on.exit(dev.off())
    draw(obj, ...)
  }
  
  # Verbose: one PNG per version
  for (nm in names(res$verbose)) {
    safe <- gsub("[^A-Za-z0-9_-]+", "_", nm)
    save_png(res$verbose[[nm]], make_path(safe, "verbose"), h = height)
  }
  
  # Stacked (basic-style panels): one tall PNG
  save_png(res$stacked, make_path("stacked"),
           h = height * length(res$basic) * 0.8,
           ht_gap = unit(4, "mm"))
}

save_cs_heatmaps(
  res1,
  dir = paste0(
    out.dir, "/results"
  )
)
