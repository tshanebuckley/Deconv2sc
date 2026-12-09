# Zheng et al. 2021 (GSE156728) multiple-myeloma 10x T cells -> CD4.rds / CD8.rds
# shaped like the TCellMap inputs (depth1_label, depth2_label, TissueType,
# CancerType, batch), as a STAND-IN atlas for the end-to-end test.
suppressPackageStartupMessages({ library(Matrix); library(Seurat); library(data.table) })
out <- commandArgs(TRUE)[1]; raw <- file.path(out, "raw"); dir.create(raw, showWarnings = FALSE, recursive = TRUE)
geo <- function(f, series) { d <- file.path(raw, f); if (!file.exists(d)) download.file(sprintf("https://ftp.ncbi.nlm.nih.gov/geo/series/%snnn/%s/suppl/%s", substr(series, 1, nchar(series) - 3), series, f), d, mode = "wb"); d }
for (f in c("GSE156728_metadata.txt.gz", "GSE156728_MM_10X.CD4.counts.txt.gz", "GSE156728_MM_10X.CD8.counts.txt.gz")) geo(f, "GSE156728")
md <- fread(file.path(raw, "GSE156728_metadata.txt.gz"))
md <- md[cancerType == "MM"]
for (L in c("CD4", "CD8")) {
  x <- fread(file.path(raw, sprintf("GSE156728_MM_10X.%s.counts.txt.gz", L)))
  genes <- x[[1]]; x[, 1 := NULL]
  m <- as(as.matrix(x), "CsparseMatrix"); rownames(m) <- genes
  if (anyDuplicated(genes)) m <- m[!duplicated(genes), ]
  mm <- md[match(colnames(m), md$cellID)]
  ok <- !is.na(mm$meta.cluster) & mm$loc %in% c("P", "T")
  meta <- data.frame(depth1_label = mm$meta.cluster[ok],
                     depth2_label = mm$meta.cluster[ok],
                     TissueType   = c(P = "Blood", T = "Tumor")[mm$loc[ok]],
                     CancerType   = "MM",
                     batch        = mm$patient[ok],
                     row.names    = colnames(m)[ok])
  o <- CreateSeuratObject(counts = m[, ok], meta.data = meta)
  saveRDS(o, file.path(out, sprintf("atlas_%s.rds", L)))
  cat(L, ":", nrow(o), "genes x", ncol(o), "cells,", length(unique(meta$depth1_label)), "states\n")
  print(table(meta$TissueType))
}
