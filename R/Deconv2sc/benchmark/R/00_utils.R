# ---------------------------------------------------------------------------
# 00_utils.R -- IO and small numeric helpers (config: 00_config.R)
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(tidyverse)
  library(yaml)
  library(Matrix)
})

#' Which methods are switched on. CIBERSORTx is never "run": its web-app
#' inputs come from --stage cibersortx and its results from
#' methods$CIBERSORTx$results_files, so it is not in this list.
enabled_methods <- function(cfg) {
  m <- names(cfg$methods)[vapply(cfg$methods, function(m) isTRUE(m$enabled), logical(1))]
  setdiff(m, "CIBERSORTx")
}

#' Per-state mean library size, written by whichever stage reads the atlas
#' (prepare, or --stage cibersortx) and used by collect to put mRNA fractions
#' on the cell scale.
libs_file <- function(cfg, res) file.path(cfg$project$cache_dir, sprintf("lib_per_state_%s.rds", res))
save_libs <- function(cfg, res, libs) if (!is.null(libs)) saveRDS(libs, libs_file(cfg, res))
read_libs <- function(cfg, res) if (file.exists(libs_file(cfg, res))) readRDS(libs_file(cfg, res))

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
