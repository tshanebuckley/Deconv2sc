# ---------------------------------------------------------------------------
# 04_query.R -- pull query cells from CuratedAtlasQueryR
#
#   get_metadata()                  a lazy DuckDB table, one row per cell
#     |> filter(include / like / exclude from the context)
#     |> get_single_cell_experiment(assays = "counts")
#     -> Seurat object (raw counts + all metadata)
#
# Raw COUNTS, never CPM: pseudo-bulk is a sum of counts, and summing CPM
# weights every cell equally regardless of depth.
#
# Gene names in CuratedAtlasQueryR are symbols, as in TCellMap.
# ---------------------------------------------------------------------------

#' Apply a context's query block to the CuratedAtlasQueryR metadata.
#' @param meta  get_metadata() result (lazy tbl) or a data frame (tests)
#' @param q     list(include = list(col = values), like = list(col = patterns),
#'                   exclude = list(col = values), prefilter_cell_types = values)
#' @return the filtered (still lazy, if `meta` was) table
apply_query_filters <- function(meta, q) {
  cols <- colnames(meta)
  .need <- function(col, what) {
    if (!col %in% cols) {
      stop(sprintf(
        "query %s: column '%s' not in CuratedAtlasQueryR metadata. Available: %s",
        what, col, paste(cols, collapse = ", ")
      ))
    }
  }

  for (col in names(q$include %||% list())) {
    v <- as.character(unlist(q$include[[col]]))
    if (!length(v)) next
    .need(col, "include")
    meta <- dplyr::filter(meta, .data[[col]] %in% !!v)
  }
  for (col in names(q$like %||% list())) {
    pats <- as.character(unlist(q$like[[col]]))
    if (!length(pats)) next
    .need(col, "like")
    # OR the patterns together; dbplyr translates %like% to SQL LIKE
    cond <- Reduce(
      function(a, b) rlang::expr(!!a | !!b),
      lapply(pats, function(p) rlang::expr(!!rlang::sym(col) %like% !!p))
    )
    meta <- dplyr::filter(meta, !!cond)
  }
  for (col in names(q$exclude %||% list())) {
    v <- as.character(unlist(q$exclude[[col]]))
    if (!length(v)) next
    .need(col, "exclude")
    meta <- dplyr::filter(meta, !(.data[[col]] %in% !!v))
  }
  ct <- as.character(unlist(q$prefilter_cell_types))
  if (length(ct)) {
    .need("cell_type_harmonised", "prefilter_cell_types")
    meta <- dplyr::filter(meta, .data$cell_type_harmonised %in% !!ct)
  }
  meta
}

#' Run the query and return a Seurat object of raw counts.
#' @param q          the context's query block
#' @param cache_dir  CuratedAtlasQueryR cache (shared across runs)
#' @param summary_columns metadata columns to tabulate in the summary
query_curated_atlas <- function(q, cache_dir, summary_columns = c(
                                  "dataset_id", "disease",
                                  "tissue", "tissue_harmonised",
                                  "assay"
                                )) {
  suppressPackageStartupMessages({
    library(CuratedAtlasQueryR)
    library(Seurat)
  })
  dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
  say("query: metadata from CuratedAtlasQueryR (cache ", cache_dir, ")")
  meta <- CuratedAtlasQueryR::get_metadata(cache_directory = cache_dir)

  sel <- apply_query_filters(meta, q)
  md <- dplyr::collect(sel)
  scol <- q$sample_col %||% "sample_"
  if (!nrow(md)) {
    stop(
      "query: no cells match this context's query block. ",
      "Run `compass explore` on the context to see the values available."
    )
  }
  if (!scol %in% colnames(md)) stop("query: sample_col '", scol, "' not in metadata")
  say(sprintf(
    "query: %d cells, %d samples, %d datasets",
    nrow(md), dplyr::n_distinct(md[[scol]]), dplyr::n_distinct(md$dataset_id)
  ))

  sce <- CuratedAtlasQueryR::get_single_cell_experiment(sel,
    assays = "counts",
    cache_directory = cache_dir
  )
  counts <- SummarizedExperiment::assay(sce, "counts")
  counts <- methods::as(counts, "CsparseMatrix") # DelayedArray -> dgCMatrix
  cd <- as.data.frame(SummarizedExperiment::colData(sce))
  rm(sce)
  gc(verbose = FALSE)

  obj <- Seurat::CreateSeuratObject(counts = counts, meta.data = cd)
  obj$.sample <- as.character(obj@meta.data[[scol]])
  say(sprintf("query: Seurat object %d genes x %d cells", nrow(obj), ncol(obj)))

  summ <- md |>
    dplyr::mutate(dplyr::across(dplyr::everything(), as.character)) |>
    dplyr::count(dplyr::across(dplyr::all_of(intersect(c(summary_columns, scol), colnames(md)))),
      name = "n_cells"
    )
  list(object = obj, summary = summ)
}

#' Value tables for writing a context's query block (compass explore).
#' Applies the context's filters, then counts the listed columns.
explore_curated_atlas <- function(q, cache_dir, columns) {
  suppressPackageStartupMessages(library(CuratedAtlasQueryR))
  meta <- CuratedAtlasQueryR::get_metadata(cache_directory = cache_dir)
  sel <- apply_query_filters(meta, q)
  out <- list()
  for (col in intersect(columns, colnames(meta))) {
    out[[col]] <- sel |>
      dplyr::count(.data[[col]], name = "n_cells") |>
      dplyr::arrange(dplyr::desc(.data$n_cells)) |>
      dplyr::collect() |>
      dplyr::rename(value = 1) |>
      dplyr::mutate(value = as.character(.data$value), column = col)
  }
  dplyr::bind_rows(out)
}

#' query.source = "file": a Seurat RDS of raw counts. `include` / `exclude`
#' apply to its metadata with the same exact-match rules as the atlas filter.
query_from_file <- function(q, path) {
  suppressPackageStartupMessages(library(Seurat))
  if (length(unlist(q$like))) {
    stop("query: `like` patterns need source 'curated_atlas'; use include/exclude for a file")
  }
  say("query: reading ", path)
  obj <- readRDS(path)
  if (!inherits(obj, "Seurat")) stop("query: ", path, " is not a Seurat object")
  md <- obj@meta.data
  keep <- if (length(q$include)) filter_by_values(md, q$include, "query") else rep(TRUE, nrow(md))
  for (col in names(q$exclude %||% list())) {
    v <- as.character(unlist(q$exclude[[col]]))
    if (!length(v)) next
    if (!col %in% colnames(md)) stop("query exclude: column '", col, "' not in metadata")
    keep <- keep & !(as.character(md[[col]]) %in% v)
  }
  scol <- q$sample_col %||% "sample_"
  if (!scol %in% colnames(md)) {
    stop("query: sample_col '", scol, "' not in metadata. Available: ", paste(colnames(md), collapse = ", "))
  }
  obj <- subset(obj, cells = colnames(obj)[keep])
  obj$.sample <- as.character(obj@meta.data[[scol]])
  say(sprintf(
    "query: %d genes x %d cells, %d samples", nrow(obj), ncol(obj),
    dplyr::n_distinct(obj$.sample)
  ))
  summ <- obj@meta.data |>
    tibble::as_tibble() |>
    dplyr::count(.data$.sample, name = "n_cells") |>
    dplyr::rename(sample = ".sample")
  list(object = obj, summary = summ)
}
