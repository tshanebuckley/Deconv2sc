# ---------------------------------------------------------------------------
# 11_bisque.R -- Bisque (reference-based decomposition)
#
# Ported from vendor/BALbenchmark/Code/03_run_deconvolution.R lines 706-868.
# The fiddly part, kept in spirit, is the phenoData layout: Bisque insists on
# columns literally named SubjectName and cellType, declared in a varMetadata
# frame, or it errors with "Cell type label not found".
#
# use.overlap = FALSE because we have no samples with BOTH bulk and single
# cell measured on the same library.  Set it TRUE only if the simulation
# produces genuinely paired libraries and you want the regression-based
# transformation Bisque learns from them.
# ---------------------------------------------------------------------------

run_bisque <- function(bulk_counts, sl, cfg, resolution) {
  suppressPackageStartupMessages({ library(Biobase); library(BisqueRNA) })
  t0 <- Sys.time()

  feat <- intersect(rownames(sl$counts), rownames(bulk_counts))
  say(sprintf("Bisque[%s]: %d shared genes", resolution, length(feat)))

  bulk.eset <- Biobase::ExpressionSet(as.matrix(bulk_counts[feat, , drop = FALSE]))

  ref  <- sl$counts[feat, , drop = FALSE]
  meta <- sl$meta
  nz   <- Matrix::colSums(ref) > 0        # all-zero cells break the regression
  if (any(!nz)) say(sprintf("Bisque[%s]: dropping %d empty cells", resolution, sum(!nz)))
  ref  <- ref[, nz, drop = FALSE]; meta <- meta[nz, , drop = FALSE]

  sc.pheno <- data.frame(check.names = FALSE, check.rows = FALSE,
                         stringsAsFactors = FALSE,
                         row.names   = colnames(ref),
                         SubjectName = meta$subject,
                         cellType    = meta$state)
  sc.meta  <- data.frame(labelDescription = c("SubjectName", "cellType"),
                         row.names        = c("SubjectName", "cellType"))
  sc.eset  <- Biobase::ExpressionSet(
    assayData = as.matrix(ref),
    phenoData = new("AnnotatedDataFrame", data = sc.pheno, varMetadata = sc.meta))

  fit <- BisqueRNA::ReferenceBasedDecomposition(bulk.eset, sc.eset, feat,
                                                use.overlap = FALSE)

  list(method = "Bisque", resolution = resolution,
       props  = as_abundance(fit$bulk.props,
                             samples = colnames(bulk_counts), method = "Bisque"),
       draws = NULL, native_bulk = NULL, extra = NULL,
       runtime = as.numeric(difftime(Sys.time(), t0, units = "secs")))
}
