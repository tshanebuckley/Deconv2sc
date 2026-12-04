# ---------------------------------------------------------------------------
# 03_simulation.R -- load and merge the sigNATURE simulation output
#
# The collaborator ships one RDS per compartment. Each is a 12-element list;
# the three pieces this benchmark needs are
#
#   $sim_bulk    genes x samples   the pseudo-bulk counts
#   $sim_counts  samples x types   how many cells of each type went into each
#                                  pseudo-bulk sample  <- the ground truth
#   $sim_percent samples x types   the same thing as percentages
#   $mk_d1       cellMarkers       the signature cellGeometry already built
#
# MERGING. The CD4 and CD8 files were generated over the same 70,777 genes in
# the same order and the same 25 sample ids, so:
#
#   bulk  = CD4$sim_bulk + CD8$sim_bulk        (element-wise sum)
#   truth = cbind(CD4$sim_counts, CD8$sim_counts), renormalised to sum to 1
#
# Use the COUNTS, not the percentages, to build the merged truth. Each
# compartment's $sim_percent sums to 100 WITHIN that compartment, and the two
# compartments contributed different numbers of cells to the same sample
# (S1: 96,402 CD4 vs 64,191 CD8). cbind-ing the percentages would silently
# assert a 50/50 CD4:CD8 split in every sample. The counts carry the real
# mixing ratio.
# ---------------------------------------------------------------------------

#' Read the two simulation RDS files, cached as a list.
load_simulation <- function(cfg, force = FALSE) {
  cache <- file.path(cfg$project$cache_dir, "simulation.rds")
  if (!force && file.exists(cache)) {
    say("simulation: reusing cache ", basename(cache))
    return(readRDS(cache))
  }
  src <- cfg$simulation
  out <- list()
  for (cmp in names(src$files)) {
    f <- src$files[[cmp]]
    if (!file.exists(f)) stop("simulation: '", cmp, "' file not found: ", f)
    say("simulation: reading ", cmp, " <- ", basename(f))
    s <- readRDS(f)
    miss <- setdiff(c(src$bulk_slot, src$truth_slot), names(s))
    if (length(miss))
      stop("simulation[", cmp, "]: missing slot(s) ", paste(miss, collapse = ", "),
           ". Available: ", paste(names(s), collapse = ", "))
    out[[cmp]] <- list(bulk  = as.matrix(s[[src$bulk_slot]]),
                       truth = as.matrix(s[[src$truth_slot]]),
                       mk    = s[[src$markers_slot %||% "mk_d1"]],
                       compartment = s$compartment %||% cmp)
    say(sprintf("  %s: bulk %d x %d, truth %d x %d (%s)",
                cmp, nrow(out[[cmp]]$bulk), ncol(out[[cmp]]$bulk),
                nrow(out[[cmp]]$truth), ncol(out[[cmp]]$truth),
                paste(colnames(out[[cmp]]$truth)[1:2], collapse = ", ")))
    rm(s); gc(verbose = FALSE)
  }
  dir.create(dirname(cache), showWarnings = FALSE, recursive = TRUE)
  saveRDS(out, cache)
  out
}

#' Element-wise sum of the per-compartment pseudo-bulk.
#' @return genes x samples numeric matrix of counts
merge_sim_bulk <- function(sim, how = "sum") {
  cmps <- names(sim)
  g <- Reduce(intersect, lapply(sim, function(x) rownames(x$bulk)))
  s <- Reduce(intersect, lapply(sim, function(x) colnames(x$bulk)))
  if (!length(g) || !length(s))
    stop("merge_sim_bulk(): compartments share no genes or no samples")

  full <- vapply(sim, function(x) nrow(x$bulk), integer(1))
  if (any(full != length(g)))
    say(sprintf("bulk: intersecting to %d genes shared by all compartments (had %s)",
                length(g), paste(full, collapse = "/")))

  acc <- matrix(0, length(g), length(s), dimnames = list(g, s))
  for (cmp in cmps) acc <- acc + sim[[cmp]]$bulk[g, s, drop = FALSE]

  if (identical(how, "mean")) acc <- acc / length(cmps)
  say(sprintf("bulk: merged %d compartments -> %d genes x %d samples (median library %.0fM)",
              length(cmps), nrow(acc), ncol(acc), stats::median(colSums(acc)) / 1e6))
  acc
}

#' Ground-truth state abundances, pooled across compartments.
#' @return states x samples, columns summing to 1
merge_sim_truth <- function(sim) {
  s <- Reduce(intersect, lapply(sim, function(x) rownames(x$truth)))
  blocks <- lapply(names(sim), function(cmp) {
    tr <- sim[[cmp]]$truth[s, , drop = FALSE]
    if (max(rowSums(tr)) <= 100.0001 && min(rowSums(tr)) >= 99.9999)
      say("truth[", cmp, "]: input is percentages; see 03_simulation.R header ",
          "-- counts are preferred so the CD4:CD8 ratio is preserved")
    tr
  })
  dup <- Reduce(intersect, lapply(blocks, colnames))
  if (length(dup))
    stop("truth: cell-type names collide across compartments: ",
         paste(dup, collapse = ", "))

  m <- do.call(cbind, blocks)                 # samples x states
  say(sprintf("truth: %d states x %d samples", ncol(m), nrow(m)))
  renorm_cols(t(m), total = 1)                # states x samples, sums to 1
}

#' Merge the per-compartment cellMarkers objects (the cheap COMPASS route --
#' reuses the signature the simulation was generated against instead of
#' rebuilding it from the raw Seurat objects).
merge_sim_markers <- function(sim, transform = "none") {
  mks <- lapply(sim, function(x) x$mk)
  if (any(vapply(mks, is.null, logical(1))))
    stop("merge_sim_markers(): a compartment has no markers slot")
  Reduce(function(a, b) cellGeometry::mergeMarkers(mk1 = a, mk2 = b,
                                                   transform = transform), mks)
}


# ---------------------------------------------------------------------------
# single_cell$mode = "seurat" -- for when the truth stops coming from the
# simulation record. Counts cells per (state, sample) in a Seurat object whose
# `sample_col` values match the bulk column names.
# ---------------------------------------------------------------------------
single_cell_truth <- function(cfg, resolution) {
  s <- cfg$single_cell$seurat
  if (is.null(s$rds))
    stop("single_cell$mode is 'seurat' but single_cell$seurat$rds is null")
  say("truth: reading single-cell object ", basename(s$rds))
  obj <- readRDS(s$rds)
  md  <- obj@meta.data

  lab <- s$label_col
  if (is.list(lab)) lab <- lab[[resolution]]
  for (nm in c(lab, s$sample_col))
    if (!nm %in% colnames(md))
      stop("truth: column '", nm, "' not in meta.data. Available: ",
           paste(colnames(md), collapse = ", "))

  tb <- table(as.character(md[[lab]]), as.character(md[[s$sample_col]]))
  say(sprintf("truth: %d states x %d samples from the single-cell object",
              nrow(tb), ncol(tb)))
  renorm_cols(as.matrix(unclass(tb)), total = 1)
}
