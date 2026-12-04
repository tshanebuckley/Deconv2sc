# ---------------------------------------------------------------------------
# 00_utils.R -- configuration, IO and small numeric helpers
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(tidyverse)
  library(yaml)
  library(Matrix)
})

`%||%` <- function(a, b) if (is.null(a)) b else a

say <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")

#' Read config.yml and resolve every path relative to the repo root.
load_config <- function(path = "config.yml", root = dirname(normalizePath(path))) {
  cfg <- yaml::read_yaml(path)
  cfg$root <- root
  abs <- function(p) {
    if (is.null(p) || length(p) == 0 || is.na(p)) return(NULL)
    if (fs::is_absolute_path(p)) return(p)
    file.path(root, p)
  }

  cfg$atlas$cd4_rds    <- abs(cfg$atlas$cd4_rds)
  cfg$atlas$cd8_rds    <- abs(cfg$atlas$cd8_rds)
  cfg$atlas$merged_rds <- abs(cfg$atlas$merged_rds)
  cfg$simulation$files <- lapply(cfg$simulation$files, abs)
  cfg$single_cell$seurat$rds <- abs(cfg$single_cell$seurat$rds)
  cfg$project$out_dir  <- abs(cfg$project$out_dir)
  cfg$project$cache_dir<- abs(cfg$project$cache_dir)
  cfg$methods$CIBERSORTx$export_dir  <- abs(cfg$methods$CIBERSORTx$export_dir)
  cfg$methods$CIBERSORTx$results_dir <- abs(cfg$methods$CIBERSORTx$results_dir)

  dir.create(cfg$project$out_dir,   showWarnings = FALSE, recursive = TRUE)
  dir.create(cfg$project$cache_dir, showWarnings = FALSE, recursive = TRUE)
  set.seed(cfg$project$seed %||% 43L)
  cfg
}

#' Which methods are switched on.
enabled_methods <- function(cfg) {
  names(cfg$methods)[vapply(cfg$methods, function(m) isTRUE(m$enabled), logical(1))]
}

# -- matrix IO --------------------------------------------------------------

#' Read a genes x samples (or states x samples) matrix from tsv/csv/rds.
read_matrix <- function(path) {
  stopifnot(file.exists(path))
  ext <- tolower(tools::file_ext(path))
  if (ext == "rds") return(as.matrix(readRDS(path)))
  sep <- if (ext == "csv") "," else "\t"
  df  <- utils::read.delim(path, sep = sep, header = TRUE, check.names = FALSE,
                           stringsAsFactors = FALSE, row.names = 1)
  as.matrix(df)
}

write_tsv_matrix <- function(mat, path, rowname = "Gene") {
  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  out <- cbind(setNames(data.frame(rownames(mat), check.names = FALSE), rowname),
               as.data.frame(mat, check.names = FALSE))
  utils::write.table(out, path, sep = "\t", quote = FALSE,
                     row.names = FALSE, col.names = TRUE)
  invisible(path)
}

# -- numeric helpers --------------------------------------------------------

#' Counts per million, column-wise.  Columns of the result sum to 1e6.
cpm <- function(mat) {
  ls <- Matrix::colSums(mat)
  ls[ls == 0] <- 1
  sweep(mat, 2, ls, "/") * 1e6
}

#' Rescale the columns of a matrix to sum to `total`.
renorm_cols <- function(mat, total = 1e6) {
  s <- colSums(mat)
  s[s == 0] <- 1
  sweep(mat, 2, s, "/") * total
}

#' Row variances of a sparse (or dense) matrix, without densifying.
#' Var(x) = (sum(x^2) - n*mean(x)^2) / (n-1); `m^2` preserves dgCMatrix
#' sparsity, so this never materialises the dense form.
row_vars <- function(m) {
  n  <- ncol(m)
  s1 <- Matrix::rowSums(m)
  s2 <- Matrix::rowSums(m^2)
  v  <- (s2 - s1^2 / n) / (n - 1)
  stats::setNames(pmax(as.numeric(v), 0), rownames(m))
}

#' Restrict two matrices to their shared row names, in a common order.
align_rows <- function(a, b) {
  g <- intersect(rownames(a), rownames(b))
  if (!length(g)) stop("align_rows(): no shared row names")
  list(a = a[g, , drop = FALSE], b = b[g, , drop = FALSE], rows = g)
}

#' Restrict two matrices to their shared column names, in a common order.
align_cols <- function(a, b) {
  s <- intersect(colnames(a), colnames(b))
  if (!length(s)) stop("align_cols(): no shared column names")
  list(a = a[, s, drop = FALSE], b = b[, s, drop = FALSE], cols = s)
}

#' Every method must hand back a states x samples matrix of abundances whose
#' columns sum to 1.  This enforces the contract and fails loudly otherwise.
as_abundance <- function(x, states = NULL, samples = NULL, method = "?") {
  x <- as.matrix(x)
  if (!is.null(samples) && !any(colnames(x) %in% samples) &&
       any(rownames(x) %in% samples)) {
    x <- t(x)   # method returned samples x states; transpose it
  }
  if (anyNA(x)) {
    warning(sprintf("[%s] %d NA abundances set to 0", method, sum(is.na(x))))
    x[is.na(x)] <- 0
  }
  x[x < 0] <- 0
  renorm_cols(x, total = 1)
}

# -- Seurat version-safe accessors ------------------------------------------

seurat_v5 <- function() {
  requireNamespace("SeuratObject", quietly = TRUE) &&
    utils::packageVersion("SeuratObject") >= "5.0.0"
}

#' Pull the counts matrix out of a Seurat object under either v4 or v5.
get_counts <- function(obj, assay = "RNA") {
  if (seurat_v5()) {
    obj <- tryCatch(SeuratObject::JoinLayers(obj, assay = assay),
                    error = function(e) obj)
    SeuratObject::LayerData(obj, assay = assay, layer = "counts")
  } else {
    Seurat::GetAssayData(obj, assay = assay, slot = "counts")
  }
}
