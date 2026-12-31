#!/usr/bin/env Rscript
# study_prepare.R -- one dataset (resolved datasets/<name>.yml) -> a bundle
#   Rscript study_prepare.R --params params.json --out bundle
# Reads the single-cell object, the bulk tables of every kind and the external
# truth tables; keeps units that have single cells and at least one bulk sample.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "_bootstrap.R"))
lib_source(c("40_study_io.R"))

p <- PARAMS
out <- getarg("--out", "bundle")
sc <- p$single_cell
say("prepare: ", p$name, " (", sc$format, ")")
use_caches(p$caches %||% list())

# ---- single cells ----------------------------------------------------------
load_sc <- function(sc) {
  switch(sc$format,
    seurat = {
      suppressPackageStartupMessages(library(SeuratObject))
      so <- readRDS(sc$file)
      X <- SeuratObject::LayerData(so, assay = sc$assay %||% "RNA", layer = sc$counts %||% "counts")
      list(X = X, md = so@meta.data, genes = NULL)
    },
    sce = {
      sce <- readRDS(sc$file)
      list(X = SummarizedExperiment::assay(sce, sc$counts %||% "counts"),
           md = as.data.frame(SummarizedExperiment::colData(sce)),
           genes = if (!is.null(sc$gene_id_column)) SummarizedExperiment::rowData(sce)[[sc$gene_id_column]])
    },
    hdf5_se = {
      sce <- HDF5Array::loadHDF5SummarizedExperiment(sc$file)
      list(X = as(SummarizedExperiment::assay(sce, sc$counts %||% "counts"), "CsparseMatrix"),
           md = as.data.frame(SummarizedExperiment::colData(sce)),
           genes = if (!is.null(sc$gene_id_column)) SummarizedExperiment::rowData(sce)[[sc$gene_id_column]])
    },
    h5ad = {
      ad <- anndataR::read_h5ad(sc$file, as = "SingleCellExperiment")
      list(X = SummarizedExperiment::assay(ad, sc$counts %||% "counts"),
           md = as.data.frame(SummarizedExperiment::colData(ad)),
           genes = if (!is.null(sc$gene_id_column)) SummarizedExperiment::rowData(ad)[[sc$gene_id_column]])
    },
    stop("unknown single_cell.format ", sc$format)
  )
}
s <- load_sc(sc)
X <- as(s$X, "CsparseMatrix")
if (!is.null(s$genes)) {
  keep <- !is.na(s$genes) & s$genes != "" & !duplicated(s$genes)
  X <- X[keep, , drop = FALSE]; rownames(X) <- s$genes[keep]
}
md <- s$md
md$cell <- colnames(X)
md$unit <- as.character(md[[sc$unit_column]])
for (lv in names(sc$labels)) {
  lm <- sc$label_map[[lv]]
  md[[lv]] <- if (!is.null(lm)) unname(unlist(lm$map)[as.character(md[[lm$from]])]) else as.character(md[[sc$labels[[lv]]]])
  drop <- unlist(sc$drop_labels[[lv]] %||% list())
  md[[lv]][md[[lv]] %in% drop] <- NA
}
keep <- !is.na(md$unit) & !(md$unit %in% unlist(sc$drop_units))
if (length(sc$keep_units)) keep <- keep & md$unit %in% unlist(sc$keep_units)
md <- md[keep, , drop = FALSE]; X <- X[, md$cell, drop = FALSE]
md$holdout <- unname(holdout_groups(unique(md$unit), sc$holdout_group)[md$unit])
meta <- tibble::as_tibble(md[, c("cell", "unit", "holdout", names(sc$labels))])
say("prepare: ", ncol(X), " cells, ", nrow(X), " genes, ", length(unique(meta$unit)), " units, ",
    length(unique(meta$holdout)), " holdout groups")

# ---- bulk ------------------------------------------------------------------
sample_units <- function(samples, stu, coldata = NULL) {
  if (isTRUE(stu$identity)) return(samples)
  if (!is.null(stu$regex)) return(sub(stu$regex, stu$replace %||% "", samples))
  if (!is.null(stu$column)) return(as.character(coldata[samples, stu$column]))
  if (!is.null(stu$file)) {
    m <- utils::read.delim(stu$file, header = TRUE, colClasses = "character")
    return(unname(setNames(m[[2]], m[[1]])[samples]))
  }
  stop("sample_to_unit: give identity, regex, column or file")
}
map_genes <- function(M, gm, rowdata = NULL) {
  if (!length(gm)) return(M)
  sym <- if (!is.null(gm$rowdata_column)) {
    as.character(rowdata[[gm$rowdata_column]])
  } else if (!is.null(gm$file)) {
    g <- utils::read.delim(gm$file, header = FALSE, colClasses = "character")
    unname(setNames(g[[gm$to_column %||% 2]], g[[gm$from_column %||% 1]])[rownames(M)])
  } else rownames(M)
  ok <- !is.na(sym) & sym != ""
  M <- M[ok, , drop = FALSE]; sym <- sym[ok]
  rowsum(as.matrix(M), sym)            # sum duplicated symbols
}
load_bulk <- function(k) {
  switch(k$format,
    tsv = , csv = list(M = read_matrix(k$file), cd = NULL, rd = NULL),
    rds_matrix = list(M = as.matrix(readRDS(k$file)), cd = NULL, rd = NULL),
    rse = {
      se <- readRDS(k$file)
      cd <- as.data.frame(SummarizedExperiment::colData(se))
      if (length(k$select)) se <- se[, cd[[k$select$column]] %in% unlist(k$select$value)]
      list(M = as.matrix(SummarizedExperiment::assay(se, k$assay %||% "counts")),
           cd = as.data.frame(SummarizedExperiment::colData(se)),
           rd = as.data.frame(SummarizedExperiment::rowData(se)))
    },
    star_dir = {
      us <- sort(unique(meta$unit))
      cols <- lapply(setNames(nm = us), function(u) {
        f <- list.files(k$file, gsub("{unit}", u, k$pattern, fixed = TRUE), full.names = TRUE)
        if (!length(f)) return(NULL)
        x <- utils::read.delim(f[1], header = FALSE, colClasses = c("character", rep("numeric", 3)))
        x <- x[!startsWith(x[[1]], "N_"), ]
        setNames(x[[k$column %||% 2]], x[[1]])
      })
      cols <- cols[!vapply(cols, is.null, TRUE)]
      g <- Reduce(intersect, lapply(cols, names))
      list(M = sapply(cols, function(v) v[g]), cd = NULL, rd = NULL)
    },
    stop("unknown bulk format ", k$format)
  )
}
bulk <- list(); bs <- list()
for (kn in names(p$bulk$kinds)) {
  k <- p$bulk$kinds[[kn]]
  b <- load_bulk(k)
  M <- map_genes(b$M, k$gene_map, b$rd)
  units <- sample_units(colnames(M), k$sample_to_unit, b$cd)
  ok <- !is.na(units) & units %in% meta$unit
  M <- M[, ok, drop = FALSE]
  bulk[[kn]] <- M
  bs[[kn]] <- tibble::tibble(sample = colnames(M), unit = units[ok], kind = kn, scale = k$scale %||% "counts")
  say("prepare: bulk ", kn, ": ", ncol(M), " samples, ", nrow(M), " genes, ", length(unique(units[ok])), " units")
}
bs <- dplyr::bind_rows(bs)
# keep only units with single cells and some bulk
meta <- meta[meta$unit %in% bs$unit, ]; X <- X[, meta$cell, drop = FALSE]
X <- X[Matrix::rowSums(X) > 0, , drop = FALSE]

# ---- external truth --------------------------------------------------------
truth <- list(); tmap <- list()
for (tn in names(p$truth$external)) {
  t <- p$truth$external[[tn]]
  d <- utils::read.csv(t$file, check.names = FALSE, colClasses = "character")
  d <- tibble::tibble(unit = d[[t$unit_column]], state = d[[t$state_column]],
                      prop = as.numeric(d[[t$prop_column]]),
                      group = if (!is.null(t$group_column)) d[[t$group_column]] else NA_character_)
  if (length(t$unit_map)) { um <- unlist(t$unit_map)[d$unit]; d$unit <- ifelse(is.na(um), d$unit, um) }
  d <- d[!(d$state %in% unlist(t$drop_states)), ]
  d <- dplyr::summarise(dplyr::group_by(d, unit, state), prop = mean(prop), .groups = "drop")
  if (isTRUE(t$complete_units_only)) d <- complete_truth(d)
  if (isTRUE(t$renormalise %||% TRUE)) d <- dplyr::mutate(dplyr::group_by(d, unit), prop = prop / sum(prop)) |> dplyr::ungroup()
  truth[[tn]] <- d
  tmap[[tn]] <- t$state_map
  say("prepare: truth ", tn, ": ", length(unique(d$unit)), " units, ", length(unique(d$state)), " states")
}

units <- bundle_write(out, X, meta, bulk, bs, truth, tmap)
summ <- meta |> dplyr::count(unit, name = "cells") |>
  dplyr::left_join(dplyr::count(bs, unit, name = "bulk_samples"), by = "unit")
readr::write_tsv(summ, file.path(out, "summary.tsv"))
say("prepare: ", length(units), " units written to ", out)
