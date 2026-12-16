# Ding et al. 2020 (GSE132044) PBMC -> query Seurat object + bulk table for the e2e test
suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
})
out <- commandArgs(TRUE)[1]
raw <- file.path(out, "raw")
dir.create(raw, showWarnings = FALSE, recursive = TRUE)
# GEO files (downloaded here if missing)
geo <- function(f, series) {
  d <- file.path(raw, f)
  url <- sprintf(
    "https://ftp.ncbi.nlm.nih.gov/geo/series/%snnn/%s/suppl/%s",
    substr(series, 1, nchar(series) - 3), series, f
  )
  if (!file.exists(d)) download.file(url, d, mode = "wb")
  d
}
for (f in c(
  "GSE132044_pbmc_hg38_count_matrix.mtx.gz", "GSE132044_pbmc_hg38_cell.tsv.gz",
  "GSE132044_pbmc_hg38_gene.tsv.gz", "GSE132044_HEK293_PBMC_TPM_bulk.tsv.gz"
)) {
  geo(f, "GSE132044")
}
m <- readMM(file.path(raw, "GSE132044_pbmc_hg38_count_matrix.mtx.gz"))
cells <- readLines(file.path(raw, "GSE132044_pbmc_hg38_cell.tsv.gz"))
genes <- readLines(file.path(raw, "GSE132044_pbmc_hg38_gene.tsv.gz"))
cat("matrix", dim(m), " cells", length(cells), " genes", length(genes), "\n")
if (nrow(m) == length(cells)) m <- t(m) # orient genes x cells
m <- as(m, "CsparseMatrix")
dimnames(m) <- list(genes, cells)
sym <- sub("^ENSG[0-9.]+_", "", genes)
m <- if (anyDuplicated(sym)) {
  cat(sum(duplicated(sym)), "duplicate symbols summed\n")
  Matrix.utils_rowsum <- function(x, g) {
    f <- factor(g, levels = unique(g))
    sparseMatrix(
      i = as.integer(f), j = seq_along(f), x = 1, dims = c(nlevels(f), length(f)),
      dimnames = list(levels(f), NULL)
    ) %*% x
  }
  Matrix.utils_rowsum(m, sym)
} else {
  rownames(m) <- sym
  m
}
exp_ <- sub("\\..*$", "", cells)
meth <- sub("^[^.]+\\.([^.]+)\\..*$", "\\1", cells)
keep <- grepl("^10x", meth)
md <- data.frame(experiment = exp_, method = meth, row.names = cells)[keep, ]
q <- CreateSeuratObject(counts = m[, keep], meta.data = md, min.features = 200)
cat("query:", nrow(q), "genes x", ncol(q), "cells\n")
print(table(q$experiment, q$method))
saveRDS(q, file.path(out, "ding_pbmc_10x.rds"))
b <- read.delim(file.path(raw, "GSE132044_HEK293_PBMC_TPM_bulk.tsv.gz"), row.names = 1, check.names = FALSE)
b <- b[, c("PBMC1", "PBMC2")]
write.table(cbind(gene = rownames(b), b), file.path(out, "ding_pbmc_bulk_tpm.tsv"),
  sep = "\t",
  quote = FALSE, row.names = FALSE
)
cat("bulk:", nrow(b), "genes x", ncol(b), "samples\n")
