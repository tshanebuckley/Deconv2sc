# ---------------------------------------------------------------------------
# 10_music.R -- MuSiC
#
# Ported from vendor/BALbenchmark/Code/03_run_deconvolution.R lines 521-612.
# Changes: single reference instead of five, no CV folds, no marker-list mode,
# and the output is transposed to the states x samples contract.
#
# MuSiC weights genes by their cross-subject consistency, which is why it
# needs `samples` (the donor column) and not just `clusters`.
# ---------------------------------------------------------------------------

run_music <- function(bulk_counts, sl, cfg, resolution) {
  suppressPackageStartupMessages({
    library(SingleCellExperiment); library(Biobase); library(MuSiC)
  })
  t0 <- Sys.time()

  feat <- intersect(rownames(sl$counts), rownames(bulk_counts))
  say(sprintf("MuSiC[%s]: %d shared genes", resolution, length(feat)))

  sce <- SingleCellExperiment(
    list(counts = as.matrix(sl$counts[feat, , drop = FALSE])),
    colData = DataFrame(sl$meta),
    rowData = DataFrame(gene = feat))

  bulk.mtx <- as.matrix(bulk_counts[feat, , drop = FALSE])

  fit <- music_prop(bulk.mtx = bulk.mtx, sc.sce = sce,
                    clusters = "state", samples = "subject", verbose = FALSE)

  list(method = "MuSiC", resolution = resolution,
       props  = as_abundance(fit$Est.prop.weighted,
                             samples = colnames(bulk.mtx), method = "MuSiC"),
       # NNLS on the same inputs, free of charge -- a useful floor to compare to
       extra  = list(NNLS = as_abundance(fit$Est.prop.allgene,
                                         samples = colnames(bulk.mtx), method = "NNLS")),
       draws = NULL, native_bulk = NULL,
       runtime = as.numeric(difftime(Sys.time(), t0, units = "secs")))
}
