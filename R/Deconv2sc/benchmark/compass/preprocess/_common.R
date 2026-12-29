# ---------------------------------------------------------------------------
# _common.R -- shared by the dataset preprocessing scripts
#
#   Rscript preprocess/<dataset>.R --data-dir <folder> [--lib path] [--<setting> value ...]
#
# Each script turns the files downloaded from GEO (kept as downloaded in
# --data-dir) into the processed files the dataset YAML (crc/config/datasets/)
# names, written into the same folder. Settings come as --flags, which
# `compass study preprocess` fills from preprocess.yml; nothing is read from
# environment variables. Defaults are the values the thesis objects were made with.
# ---------------------------------------------------------------------------
.args <- commandArgs(trailingOnly = TRUE)
arg <- function(flag, default = NULL) {
  i <- which(.args == paste0("--", flag))
  if (!length(i) || i[1] == length(.args)) return(default)
  .args[i[1] + 1]
}
num <- function(flag, default) as.numeric(arg(flag, default))
.lib <- arg("lib")
if (!is.null(.lib)) .libPaths(c(.lib, .libPaths()))
suppressPackageStartupMessages({library(Seurat); library(dplyr)})
say <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")

DATA_DIR <- arg("data-dir")
if (is.null(DATA_DIR) || !dir.exists(DATA_DIR)) stop("--data-dir must name the dataset's folder of downloaded files")
DATA_DIR <- normalizePath(DATA_DIR)
SEED <- as.integer(num("seed", 42))
set.seed(SEED)

#' Unpack a tar archive (or the entries matching `pattern`) into `exdir`, once.
untar_once <- function(tar, exdir, pattern = NULL) {
  if (!file.exists(tar)) stop("missing download: ", tar)
  files <- utils::untar(tar, list = TRUE)
  want <- if (is.null(pattern)) files else grep(pattern, files, value = TRUE)
  if (all(file.exists(file.path(exdir, want)))) return(invisible(exdir))
  dir.create(exdir, showWarnings = FALSE, recursive = TRUE)
  utils::untar(tar, files = if (is.null(pattern)) NULL else want, exdir = exdir)
  say("unpacked ", length(want), " entries of ", basename(tar), " into ", exdir)
  invisible(exdir)
}

#' One 10x-style sample (matrix / barcodes / features files) as a Seurat object;
#' gene symbols as feature names, cells named <sample>_<barcode>.
read_sample <- function(mtx, barcodes, features, sample, min_cells = 0) {
  m <- Seurat::ReadMtx(mtx = mtx, cells = barcodes, features = features)
  colnames(m) <- paste0(sample, "_", colnames(m))
  o <- CreateSeuratObject(m, project = sample, min.cells = min_cells)
  o$orig.ident <- sample   # Seurat would otherwise take the cell name up to its first "_"
  o
}

#' Merge per-sample objects into one object with a single counts layer.
merge_samples <- function(objs) {
  o <- if (length(objs) > 1) merge(objs[[1]], objs[-1]) else objs[[1]]
  SeuratObject::JoinLayers(o)
}

#' Standard Seurat clustering: log-normalise, 2,000 variable genes (vst), scale,
#' PCA, shared-nearest-neighbour graph on the first `dims` PCs, Louvain at each
#' resolution in turn (the last one ends up in seurat_clusters).
cluster_cells <- function(o, dims, resolutions, npcs = 30, nfeatures = 2000, umap = FALSE) {
  o <- NormalizeData(o, verbose = FALSE)
  o <- FindVariableFeatures(o, nfeatures = nfeatures, verbose = FALSE)
  o <- ScaleData(o, verbose = FALSE)
  o <- RunPCA(o, npcs = npcs, seed.use = SEED, verbose = FALSE)
  o <- FindNeighbors(o, dims = seq_len(dims), verbose = FALSE)
  for (r in resolutions) o <- FindClusters(o, resolution = r, verbose = FALSE)
  if (umap) o <- RunUMAP(o, dims = seq_len(dims), seed.use = SEED, verbose = FALSE)
  o
}

#' Genes x samples table with the gene column first, genes in C-locale order.
write_bulk <- function(tab, gene_col, file) {
  tab <- tab[order(tab[[gene_col]], method = "radix"), ]
  readr::write_tsv(tab, file)
  say("wrote ", file, " (", nrow(tab), " genes x ", ncol(tab) - 1, " samples)")
}
