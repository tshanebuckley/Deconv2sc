#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# fetch_ding_pbmc.R -- the real paired dataset: Ding et al. 2020 PBMC
#
#   Rscript R/Deconv2sc/benchmark/compass/scripts/fetch_ding_pbmc.R [out_dir]
#
#   out_dir  default: ../data/ding_pbmc (where contexts/ding_pbmc.yml looks)
#
# Ding J. et al., "Systematic comparison of single-cell and single-nucleus
# RNA-sequencing methods", Nat Biotechnol 38:737 (2020); GEO GSE132044.
# Each PBMC experiment (PBMC1, PBMC2) started from ONE sample split into
# aliquots: one per scRNA-seq method and one for bulk RNA-seq -- a true
# same-aliquot pairing.
#
# Writes
#   ding_pbmc_10x.rds        Seurat object: the 10x Chromium cells (v2, v3) of
#                            both experiments, raw counts, gene SYMBOLS;
#                            metadata `experiment` (PBMC1/PBMC2) and `method`
#   ding_pbmc_bulk_tpm.tsv   genes x {PBMC1, PBMC2} bulk, ENSG..._SYMBOL ids
#                            (the context strips the prefix). GEO has TPM only.
#   raw/                     the GEO downloads (kept; re-runs skip them)
#
# Needs Matrix and Seurat; internet on the node it runs on (~130 MB).
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({ library(Matrix); library(Seurat) })

.here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
out <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(out)) out <- file.path(.here, "..", "data", "ding_pbmc")
raw <- file.path(out, "raw")
dir.create(raw, showWarnings = FALSE, recursive = TRUE)
out <- normalizePath(out)
options(timeout = 3600)

geo <- function(f) {
  d <- file.path(raw, f)
  if (!file.exists(d)) {
    url <- paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE132nnn/GSE132044/suppl/", f)
    message("downloading ", url)
    download.file(url, d, mode = "wb")
  }
  d
}

m     <- readMM(geo("GSE132044_pbmc_hg38_count_matrix.mtx.gz"))
cells <- readLines(geo("GSE132044_pbmc_hg38_cell.tsv.gz"))
genes <- readLines(geo("GSE132044_pbmc_hg38_gene.tsv.gz"))
if (nrow(m) == length(cells)) m <- t(m)                    # genes x cells
m <- as(m, "CsparseMatrix"); dimnames(m) <- list(genes, cells)

# ENSG..._SYMBOL -> SYMBOL (the atlas uses symbols); duplicates are summed
sym <- sub("^ENSG[0-9.]+_", "", genes)
if (anyDuplicated(sym)) {
  message(sum(duplicated(sym)), " duplicated symbols summed")
  f <- factor(sym, levels = unique(sym))
  agg <- sparseMatrix(i = as.integer(f), j = seq_along(f), x = 1,
                      dims = c(nlevels(f), length(f)), dimnames = list(levels(f), NULL))
  m <- agg %*% m
} else rownames(m) <- sym

# cell ids are <experiment>.<method>.<barcode>
experiment <- sub("\\..*$", "", cells)
method     <- sub("^[^.]+\\.([^.]+)\\..*$", "\\1", cells)
keep <- grepl("^10x", method)
md <- data.frame(experiment = experiment, method = method, row.names = cells)[keep, ]
q <- CreateSeuratObject(counts = m[, keep], meta.data = md, min.features = 200)
saveRDS(q, file.path(out, "ding_pbmc_10x.rds"))
message(sprintf("query: %d genes x %d cells", nrow(q), ncol(q)))
print(table(q$experiment, q$method))

b <- read.delim(geo("GSE132044_HEK293_PBMC_TPM_bulk.tsv.gz"), row.names = 1, check.names = FALSE)
b <- b[, c("PBMC1", "PBMC2")]
write.table(cbind(gene = rownames(b), b), file.path(out, "ding_pbmc_bulk_tpm.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
message(sprintf("bulk: %d genes x %d samples (TPM)", nrow(b), ncol(b)))
message("done -> ", out)
