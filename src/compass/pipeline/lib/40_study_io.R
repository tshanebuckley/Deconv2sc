# ---------------------------------------------------------------------------
# 40_study_io.R -- the dataset bundle every `compass study` step reads
#
# A bundle is plain files, so R and Python steps read the same data:
#   counts.mtx.gz   genes x cells raw counts (MatrixMarket)
#   genes.txt       gene names (rows)
#   cells.txt       cell ids (columns)
#   meta.tsv        cell, unit, holdout (units held out together, e.g. a donor's tissue blocks;
#                   = unit unless the dataset sets holdout_group), one column per annotation level
#   bulk/<kind>.tsv genes x samples (first column gene)
#   bulk_samples.tsv  sample, unit, kind, scale
#   truth/<name>.tsv  unit, state, prop (external truth tables, already mapped)
#   truth_map.json    single-cell label -> truth state, per truth and level
#   units.txt       units with single cells and at least one bulk sample
#   summary.tsv     counts per unit
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(Matrix)
  library(jsonlite)
})

bundle_write <- function(dir, X, meta, bulk, bulk_samples, truth = list(), truth_map = list()) {
  dir.create(file.path(dir, "bulk"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(dir, "truth"), showWarnings = FALSE)
  stopifnot(identical(colnames(X), meta$cell))
  Matrix::writeMM(as(X, "CsparseMatrix"), file.path(dir, "counts.mtx"))
  R.utils_gzip(file.path(dir, "counts.mtx"))
  writeLines(rownames(X), file.path(dir, "genes.txt"))
  writeLines(colnames(X), file.path(dir, "cells.txt"))
  readr::write_tsv(meta, file.path(dir, "meta.tsv"))
  for (k in names(bulk)) write_tsv_matrix(bulk[[k]], file.path(dir, "bulk", paste0(k, ".tsv")), rowname = "gene")
  readr::write_tsv(bulk_samples, file.path(dir, "bulk_samples.tsv"))
  for (t in names(truth)) readr::write_tsv(truth[[t]], file.path(dir, "truth", paste0(t, ".tsv")))
  writeLines(jsonlite::toJSON(truth_map, auto_unbox = TRUE, pretty = TRUE), file.path(dir, "truth_map.json"))
  units <- sort(intersect(unique(meta$unit), unique(bulk_samples$unit)))
  writeLines(units, file.path(dir, "units.txt"))
  invisible(units)
}

# gzip without extra packages
R.utils_gzip <- function(path) {
  con_in <- file(path, "rb"); con_out <- gzfile(paste0(path, ".gz"), "wb")
  while (length(b <- readBin(con_in, "raw", 1e7))) writeBin(b, con_out)
  close(con_in); close(con_out); unlink(path)
}

bundle_read <- function(dir, counts = TRUE) {
  meta <- readr::read_tsv(file.path(dir, "meta.tsv"), show_col_types = FALSE, col_types = readr::cols(.default = "c"))
  X <- NULL
  if (counts) {
    X <- as(Matrix::readMM(file.path(dir, "counts.mtx.gz")), "CsparseMatrix")
    dimnames(X) <- list(readLines(file.path(dir, "genes.txt")), readLines(file.path(dir, "cells.txt")))
  }
  bs <- readr::read_tsv(file.path(dir, "bulk_samples.tsv"), show_col_types = FALSE, col_types = readr::cols(.default = "c"))
  bulk <- lapply(setNames(nm = unique(bs$kind)), function(k) read_matrix(file.path(dir, "bulk", paste0(k, ".tsv"))))
  tf <- list.files(file.path(dir, "truth"), "\\.tsv$", full.names = TRUE)
  truth <- lapply(setNames(tf, sub("\\.tsv$", "", basename(tf))), function(f) {
    readr::read_tsv(f, show_col_types = FALSE, col_types = readr::cols(unit = "c", state = "c", prop = "d"))
  })
  tm <- file.path(dir, "truth_map.json")
  list(X = X, meta = meta, bulk = bulk, bulk_samples = bs, truth = truth,
       truth_map = if (file.exists(tm)) jsonlite::fromJSON(tm, simplifyVector = FALSE) else list(),
       units = readLines(file.path(dir, "units.txt")))
}

#' Group that is held out together for each unit (named vector unit -> group), from the
#' dataset's single_cell.holdout_group {regex, replace}; no setting = every unit on its own.
holdout_groups <- function(units, spec = NULL) {
  g <- if (is.null(spec) || is.null(spec$regex)) units else sub(spec$regex, spec$replace %||% "", units)
  setNames(g, units)
}
#' The same mapping read back from a bundle's meta (bundles without the column: unit = group).
unit_groups <- function(meta) {
  if (!"holdout" %in% names(meta)) return(holdout_groups(unique(meta$unit)))
  d <- dplyr::distinct(meta, unit, holdout); setNames(d$holdout, d$unit)
}
#' Rows of meta that may serve as reference for `unit`: every cell outside its holdout group.
outside_group <- function(meta, unit) { ug <- unit_groups(meta); unname(ug[meta$unit] != ug[[unit]]) }

#' Keep only the units of an external truth table that have every state.
complete_truth <- function(d) {
  n <- length(unique(d$state))
  dplyr::filter(dplyr::group_by(d, unit), dplyr::n_distinct(state) == n) |> dplyr::ungroup()
}

#' Single-cell truth: proportions of each state per unit at one level.
sc_truth <- function(meta, level) {
  meta |>
    dplyr::filter(!is.na(.data[[level]])) |>
    dplyr::count(unit, state = .data[[level]]) |>
    dplyr::group_by(unit) |>
    dplyr::mutate(prop = n / sum(n)) |>
    dplyr::ungroup()
}

#' Map single-cell state proportions to an external truth's states (sums
#' states that map to the same truth state, drops unmapped ones, renormalises).
map_states <- function(df, map, value = "est", by = character()) {
  if (is.null(map) || !length(map)) return(df)
  m <- unlist(map)
  df |>
    dplyr::mutate(state = unname(m[state])) |>
    dplyr::filter(!is.na(state)) |>
    dplyr::group_by(dplyr::across(dplyr::all_of(c(by, "state")))) |>
    dplyr::summarise(!!value := sum(.data[[value]]), .groups = "drop") |>
    dplyr::group_by(dplyr::across(dplyr::all_of(by))) |>
    dplyr::mutate(!!value := .data[[value]] / sum(.data[[value]])) |>
    dplyr::ungroup()
}

#' Point a tool's cache / temp folder at the configured path for this process
#' only (ExperimentHub and tempdir read these variables; the value comes from
#' execution.yml, never from the user's shell).
use_caches <- function(caches) {
  if (!is.null(caches$experimenthub)) Sys.setenv(EXPERIMENT_HUB_CACHE = caches$experimenthub)
  if (!is.null(caches$tmp)) {
    dir.create(caches$tmp, recursive = TRUE, showWarnings = FALSE)
    Sys.setenv(TMPDIR = caches$tmp)
  }
}
