# ---------------------------------------------------------------------------
# 07_simulation.R -- a context whose bulk AND truth are a simulation record
#
# For pseudo-bulk simulated elsewhere (the collaborator's sigNATURE files):
# one RDS per compartment, each a list carrying
#   $sim_bulk    genes x samples   the pseudo-bulk counts
#   $sim_counts  samples x types   cells of each type in each sample (truth)
# No query, no label transfer: the truth is read from the record.
#
# MERGING (as the benchmark's 03_simulation.R):
#   bulk  = sum over compartments of sim_bulk          (same genes, same samples)
#   truth = cbind of sim_counts, renormalised to sum 1  (COUNTS, not percentages:
#           each compartment's percentages sum to 100 within that compartment,
#           and the compartments contributed different cell numbers to the same
#           sample, so binding percentages would assert a 50/50 split)
#
# A simulation is pseudo-bulk, so COMPASS runs with the pseudo-bulk settings
# and the raw signature (no marker_pipeline amplification).
# ---------------------------------------------------------------------------

#' Read the per-compartment simulation files.
#' @param files named list, compartment -> RDS path
#' @return named list of list(bulk, truth)
load_simulation_files <- function(files, bulk_slot = "sim_bulk", truth_slot = "sim_counts") {
  if (!length(files)) stop("simulation: no files")
  out <- list()
  for (cmp in names(files)) {
    f <- files[[cmp]]
    if (!file.exists(f)) stop("simulation: '", cmp, "' file not found: ", f)
    say("simulation: reading ", cmp, " <- ", basename(f))
    s <- readRDS(f)
    miss <- setdiff(c(bulk_slot, truth_slot), names(s))
    if (length(miss)) {
      stop(
        "simulation[", cmp, "]: ", basename(f), " has no slot(s) ", paste(miss, collapse = ", "),
        ". Available: ", paste(names(s), collapse = ", "),
        ". Each resolution needs ground truth AT THAT RESOLUTION."
      )
    }
    out[[cmp]] <- list(bulk = as.matrix(s[[bulk_slot]]), truth = as.matrix(s[[truth_slot]]))
    say(sprintf(
      "  %s: bulk %d x %d, truth %d x %d", cmp, nrow(out[[cmp]]$bulk),
      ncol(out[[cmp]]$bulk), nrow(out[[cmp]]$truth), ncol(out[[cmp]]$truth)
    ))
    rm(s)
    gc(verbose = FALSE)
  }
  out
}

#' Element-wise sum (or mean) of the per-compartment pseudo-bulk.
merge_sim_bulk <- function(sim, how = "sum") {
  g <- Reduce(intersect, lapply(sim, function(x) rownames(x$bulk)))
  s <- Reduce(intersect, lapply(sim, function(x) colnames(x$bulk)))
  if (!length(g) || !length(s)) stop("merge_sim_bulk(): compartments share no genes or no samples")
  full <- vapply(sim, function(x) nrow(x$bulk), integer(1))
  if (any(full != length(g))) {
    say(sprintf(
      "bulk: intersecting to %d genes shared by all compartments (had %s)",
      length(g), paste(full, collapse = "/")
    ))
  }
  acc <- matrix(0, length(g), length(s), dimnames = list(g, s))
  for (cmp in names(sim)) acc <- acc + sim[[cmp]]$bulk[g, s, drop = FALSE]
  if (identical(how, "mean")) acc <- acc / length(sim)
  say(sprintf(
    "bulk: merged %d compartments -> %d genes x %d samples (median library %.0fM)",
    length(sim), nrow(acc), ncol(acc), stats::median(colSums(acc)) / 1e6
  ))
  acc
}

#' Ground-truth abundances pooled across compartments: states x samples, sum 1.
merge_sim_truth <- function(sim) {
  s <- Reduce(intersect, lapply(sim, function(x) rownames(x$truth)))
  blocks <- lapply(names(sim), function(cmp) {
    tr <- sim[[cmp]]$truth[s, , drop = FALSE]
    if (max(rowSums(tr)) <= 100.0001 && min(rowSums(tr)) >= 99.9999) {
      say(
        "truth[", cmp, "]: input looks like percentages -- counts are preferred ",
        "so the ratio between compartments is preserved"
      )
    }
    tr
  })
  dup <- Reduce(intersect, lapply(blocks, colnames))
  if (length(dup)) stop("truth: cell-type names collide across compartments: ", paste(dup, collapse = ", "))
  m <- do.call(cbind, blocks) # samples x states
  say(sprintf("truth: %d states x %d samples", ncol(m), nrow(m)))
  renorm_cols(t(m), total = 1)
}
