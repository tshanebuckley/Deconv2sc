# ---------------------------------------------------------------------------
# 02_context.R -- contexts: which atlas cells form the reference
#
# A context's `atlas:` block is   metadata column -> allowed values,
# ANDed across columns -- the same format COMPASS's filters.file takes, so
# label transfer and deconvolution see exactly the same reference cells.
#
# Matching is exact and deliberately strict: a column that does not exist, or
# a filter that keeps nothing, stops the step and lists the values that DO
# exist. A silent empty context would otherwise surface hours later as an
# empty reference.
# ---------------------------------------------------------------------------

#' Read a step's parameters (written by Nextflow from the resolved config).
read_params <- function(path) {
  if (!file.exists(path)) stop("params file not found: ", path)
  jsonlite::fromJSON(path,
    simplifyVector = TRUE, simplifyDataFrame = FALSE,
    simplifyMatrix = FALSE
  )
}

#' Rows of `md` passing every filter in `filters` (column -> allowed values).
#' @param what label for messages ("atlas", "query")
#' @return logical vector, length nrow(md)
filter_by_values <- function(md, filters, what = "atlas") {
  keep <- rep(TRUE, nrow(md))
  if (!length(filters)) {
    say(what, ": no filters -- keeping all ", nrow(md), " cells")
    return(keep)
  }
  for (col in names(filters)) {
    allowed <- as.character(unlist(filters[[col]]))
    if (!length(allowed)) next
    if (!col %in% colnames(md)) {
      stop(sprintf(
        "%s filter: column '%s' not in metadata. Available: %s",
        what, col, paste(colnames(md), collapse = ", ")
      ))
    }
    vals <- as.character(md[[col]])
    hit <- vals %in% allowed
    unknown <- setdiff(allowed, unique(vals))
    if (length(unknown)) {
      say(sprintf(
        "%s filter: %s value(s) not present: %s", what, col,
        paste(unknown, collapse = ", ")
      ))
    }
    keep <- keep & hit
    say(sprintf(
      "%s filter: %s in {%s} -> %d cells remain",
      what, col, paste(allowed, collapse = ", "), sum(keep)
    ))
  }
  if (!any(keep)) {
    seen <- vapply(names(filters), function(col) {
      if (!col %in% colnames(md)) {
        return(sprintf("%s: <missing>", col))
      }
      tb <- sort(table(as.character(md[[col]])), decreasing = TRUE)
      sprintf("%s: %s", col, paste(sprintf("%s (%d)", names(tb), as.integer(tb))[seq_len(min(25, length(tb)))],
        collapse = ", "
      ))
    }, character(1))
    stop(
      what, " filters keep no cells. Values present:\n  ",
      paste(seen, collapse = "\n  ")
    )
  }
  keep
}

#' Write a context's atlas filter as the YAML build_cell_markers() reads.
write_filters_yaml <- function(filters, path) {
  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  yaml::write_yaml(lapply(filters, function(v) as.list(as.character(unlist(v)))), path)
  invisible(path)
}

#' Counts of cells per value combination, for writing context filters.
metadata_summary <- function(md, columns, label_cols = character(0)) {
  columns <- intersect(c(columns, label_cols), colnames(md))
  if (!length(columns)) {
    return(tibble::tibble())
  }
  md[, columns, drop = FALSE] |>
    tibble::as_tibble() |>
    dplyr::mutate(dplyr::across(dplyr::everything(), as.character)) |>
    dplyr::count(dplyr::across(dplyr::all_of(columns)), name = "n_cells") |>
    dplyr::arrange(dplyr::desc(.data$n_cells))
}
