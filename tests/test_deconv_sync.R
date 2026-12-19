#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# tests/test_deconv_sync.R -- deconvolve()'s bulk sync keeps a chosen gene set
#
#   Rscript tests/test_deconv_sync.R <markers_raw.rds> <bulk.tsv>
#
# <bulk.tsv>: genes in the first column (ENSG..._SYMBOL or symbols), samples
# after. Trims the signature with trim_coexp()/apply_marker_set() and checks
# that sync_markers_to_bulk() keeps exactly that set (minus genes absent from
# the bulk), where cellGeometry::updateMarkers(bulkdata=) reselects it.
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({ library(testthat); library(cellGeometry) })
args <- commandArgs(trailingOnly = TRUE)
R <- normalizePath(file.path("R", "Deconv2sc", "R"))
for (f in c("utils.R", "markers.R", "deconv.R")) source(file.path(R, f))
mk <- readRDS(args[1])
b <- read.delim(args[2], check.names = FALSE)
g <- sub("^ENSG[0-9.]+_", "", b[[1]]); bulk <- rowsum(as.matrix(b[, -1, drop = FALSE]), g)

trimmed <- apply_marker_set(mk, trim_coexp(mk, threshold = 0.8))
want <- intersect(unique(unlist(trimmed$geneset)), rownames(bulk))

test_that("sync keeps the trimmed gene set", {
  s <- sync_markers_to_bulk(trimmed, bulk)
  expect_setequal(unique(unlist(s$geneset)), want)
  expect_equal(colnames(s$genemeans), colnames(trimmed$genemeans))
})
test_that("updateMarkers(bulkdata=) alone would not (the bug this guards)", {
  u <- updateMarkers(trimmed, bulkdata = bulk, verbose = FALSE)
  expect_false(setequal(unique(unlist(u$geneset)), want))
})
test_that("a raw signature keeps its genes present in the bulk", {
  s <- sync_markers_to_bulk(mk, bulk)
  expect_setequal(unique(unlist(s$geneset)), intersect(unique(unlist(mk$geneset)), rownames(bulk)))
})
