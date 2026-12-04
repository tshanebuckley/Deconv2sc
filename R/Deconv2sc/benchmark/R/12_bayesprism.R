# ---------------------------------------------------------------------------
# 12_bayesprism.R -- BayesPrism
#
# Ported from vendor/BALbenchmark/Code/03_run_deconvolution.R lines 1059-1149.
#
# TWO DEPARTURES FROM THE BAL CODE, both because our input is simulated:
#
#  a) gene filtering is OFF by default.  cleanup.genes() and
#     select.gene.type() match gene names against built-in human symbol lists
#     (ribosomal, chrM, MALAT1, protein_coding...).  If the simulation emits
#     synthetic gene ids they match nothing and the filters delete the whole
#     matrix.  Turn cleanup_genes / protein_coding on in config.yml once you
#     have confirmed the atlas uses real HGNC symbols.
#
#  b) cell.state.labels == cell.type.labels, as in the BAL code.  BayesPrism's
#     two-tier design wants several transcriptional *states* nested inside each
#     *type*; our "resolution" axis is exactly that distinction, so each
#     resolution is run as a flat one-tier problem.
#
# NATIVE RECONSTRUCTION -- read before trusting it:
#   get.exp() returns Z, the Gibbs allocation of the OBSERVED counts among
#   cell types.  Z sums over types back to the observed bulk essentially by
#   construction, so "sum_Z" reconstructs with R^2 ~ 1 and measures nothing.
#   The honest native prediction is "psi_theta": the updated reference profile
#   (bp@reference.update@psi_env) times the final theta.  That is a genuine
#   prediction because psi is shared across samples while theta is not.
# ---------------------------------------------------------------------------

run_bayesprism <- function(bulk_counts, sl, cfg, resolution) {
  suppressPackageStartupMessages(library(BayesPrism))
  t0  <- Sys.time()
  opt <- cfg$methods$BayesPrism

  feat <- intersect(rownames(sl$counts), rownames(bulk_counts))
  # BayesPrism wants cells x genes and samples x genes
  sc.dat   <- t(as.matrix(sl$counts[feat, , drop = FALSE]))
  bulk.dat <- t(as.matrix(bulk_counts[feat, , drop = FALSE]))
  labels   <- sl$meta$state

  if (isTRUE(opt$cleanup_genes)) {
    sc.dat <- cleanup.genes(input = sc.dat, input.type = "count.matrix",
                            species = opt$species %||% "hs",
                            gene.group = c("Rb", "Mrp", "other_Rb", "chrM",
                                           "MALAT1", "chrX", "chrY"),
                            exp.cells = 5)
  }
  if (isTRUE(opt$protein_coding)) {
    sc.dat <- select.gene.type(sc.dat, gene.type = "protein_coding")
  }
  say(sprintf("BayesPrism[%s]: %d genes after filtering", resolution, ncol(sc.dat)))

  myPrism <- new.prism(reference = sc.dat, mixture = bulk.dat,
                       input.type = "count.matrix",
                       cell.type.labels = labels, cell.state.labels = labels,
                       key = NULL, outlier.cut = 0.01, outlier.fraction = 0.1)

  bp <- run.prism(prism = myPrism, n.cores = opt$n_cores %||% 1L)

  theta <- get.fraction(bp = bp, which.theta = "final", state.or.type = "type")

  native <- NULL
  if (isTRUE(opt$native)) {
    native <- tryCatch(
      .bp_native_bulk(bp, mode = opt$native_mode %||% "psi_theta",
                      genes = colnames(bulk.dat), samples = rownames(bulk.dat)),
      error = function(e) { say("BayesPrism: native reconstruction unavailable -- ",
                                conditionMessage(e)); NULL })
  }

  list(method = "BayesPrism", resolution = resolution,
       props  = as_abundance(theta, samples = colnames(bulk_counts),
                             method = "BayesPrism"),
       draws = NULL, native_bulk = native, extra = NULL,
       runtime = as.numeric(difftime(Sys.time(), t0, units = "secs")))
}

# -- native reconstruction --------------------------------------------------
.bp_native_bulk <- function(bp, mode, genes, samples) {

  if (identical(mode, "sum_Z")) {
    # Degenerate by construction; provided only for completeness.
    types <- colnames(get.fraction(bp = bp, which.theta = "final",
                                   state.or.type = "type"))
    acc <- NULL
    for (k in types) {
      Zk  <- get.exp(bp = bp, state.or.type = "type", cell.name = k)  # samples x genes
      acc <- if (is.null(acc)) Zk else acc + Zk
    }
    return(renorm_cols(t(acc)[genes, samples, drop = FALSE]))
  }

  # psi_theta: updated reference profile %*% final theta
  theta <- bp@posterior.theta_f@theta          # samples x cell types
  psi   <- bp@reference.update@psi_env         # cell types x genes (usually)
  if (is.null(psi)) stop("reference.update@psi_env is empty; was update.gibbs=TRUE?")

  # orient psi as genes x cell types by matching names, not by assuming
  if (!is.null(rownames(psi)) && all(colnames(theta) %in% rownames(psi))) psi <- t(psi)
  if (!all(colnames(theta) %in% colnames(psi)))
    stop("cannot align psi_env to theta cell types")

  psi  <- psi[, colnames(theta), drop = FALSE]
  g    <- intersect(rownames(psi), genes)
  Bhat <- psi[g, , drop = FALSE] %*% t(theta)
  renorm_cols(Bhat[, samples, drop = FALSE])
}
