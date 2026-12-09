# ---------------------------------------------------------------------------
# 06_bulk.R -- the bulk side of a context, and its ground truth
#
# Two kinds of bulk, chosen per context (`bulk:` in the context file):
#
#  PSEUDO-BULK (no `bulk:`)  made from the labelled query cells with
#    cellGeometry's own simulator, simulate_bulk() in its single-cell mode:
#    for each sample it draws cells of each state from the count matrix in the
#    amounts given by a samples x states cell-count matrix, and sums them.
#    That count matrix IS the truth. Where it comes from (`simulate.samples`):
#      "observed"   each real query sample's own kept-cell counts, drawn from
#                   that sample's own cells -- donor identity is preserved and
#                   the compositions are the real ones
#      "generated"  generate_samples(): random compositions (uniform or
#                   Dirichlet), drawn from the pooled cells of all samples --
#                   the collaborator's sigNATURE design; much wider spread of
#                   each state, which per-state R^2 needs, but samples mix donors
#
#  REAL BULK (`bulk: {counts: ...}`)  a measured genes x samples count matrix.
#    The truth is the kept-cell label fractions of the MATCHING single-cell
#    sample (paired aliquots), via `bulk.sample_map` or identical names.
#
# In both cases the truth is a CELL fraction among kept (gated, confidently
# labelled) cells, with a row
# for every reference state (zeros included) so estimates always align.
# ---------------------------------------------------------------------------

#' Kept-cell counts per sample x state; drops samples below `min_cells`.
#' @return list(counts = integer matrix samples x states, dropped = sample ids)
kept_label_counts <- function(labels, states, min_cells = 0) {
  lab <- labels[labels$kept, , drop = FALSE]
  off <- setdiff(unique(lab$label), states)
  if (length(off))
    stop("labels not in the reference state list: ", paste(off, collapse = ", "))
  n_per <- table(lab$sample)
  small <- names(n_per)[n_per < min_cells]
  keep  <- sort(setdiff(names(n_per), small))
  if (length(small))
    say(sprintf("bulk: %d sample(s) below %d kept cells dropped", length(small), min_cells))
  if (!length(keep))
    stop("no sample has >= ", min_cells, " kept cells. Lower min_cells_per_sample ",
         "or check the label-transfer summary.")
  lab <- lab[lab$sample %in% keep, , drop = FALSE]
  tb <- table(factor(lab$sample, levels = keep), factor(lab$label, levels = states))
  m <- matrix(as.integer(tb), nrow = length(keep), dimnames = list(keep, states))
  list(counts = m, dropped = small)
}

#' Which cells count. "labelled": cells that passed the gate (all of them when
#' the gate is off) AND the label-confidence threshold -- i.e. `kept`.
#' "tcells" is the old name for the same thing and is accepted.
.check_scope <- function(opt) {
  scope <- opt$scope %||% "labelled"
  if (!scope %in% c("labelled", "tcells"))
    stop("bulk: scope '", scope, "' is not implemented. Only 'labelled' is: a ",
         "whole-tissue bulk needs reference types for every cell it contains.")
}

.restrict_genes <- function(m, atlas_genes, opt, what = "query") {
  if (!isTRUE(opt$restrict_to_atlas_genes %||% TRUE) || is.null(atlas_genes)) return(m)
  g <- intersect(rownames(m), atlas_genes)
  say(sprintf("bulk: %d of %d %s genes are in the atlas (%d dropped)",
              length(g), nrow(m), what, nrow(m) - length(g)))
  if (length(g) < 1000) stop("bulk: only ", length(g), " genes shared with the atlas -- ",
                             "are both on gene symbols?")
  m[g, , drop = FALSE]
}

#' Pseudo-bulk from labelled query cells with cellGeometry::simulate_bulk().
#' @param counts  genes x cells raw counts (dgCMatrix), colnames = cell ids
#' @param labels  label table from project_query(): cell, sample, label, kept
#' @param states  reference states (truth rows), in order
#' @param opt     steps/pseudobulk.yml merged with the context's overrides
#' @return list(bulk = genes x samples, truth = states x samples, summary, sample_counts)
make_pseudobulk <- function(counts, labels, states, opt, atlas_genes = NULL) {
  .check_scope(opt)
  sim <- opt$simulate %||% list()
  mode <- sim$samples %||% "observed"
  times <- sim$times %||% 1
  smeth <- sim$method %||% "dirichlet"
  set.seed(sim$seed %||% 43L)

  labels <- labels[labels$cell %in% colnames(counts), , drop = FALSE]
  kc <- kept_label_counts(labels, states, opt$min_cells_per_sample %||% 200)
  lab <- labels[labels$kept & labels$sample %in% rownames(kc$counts), , drop = FALSE]
  counts <- .restrict_genes(counts, atlas_genes, opt)

  if (identical(mode, "observed")) {
    # one simulate_bulk() call per real sample, on that sample's own cells
    cols <- lapply(rownames(kc$counts), function(s) {
      li <- lab[lab$sample == s, , drop = FALSE]
      present <- states[kc$counts[s, ] > 0]
      smp <- kc$counts[s, present, drop = FALSE]
      cellGeometry::simulate_bulk(counts[, li$cell, drop = FALSE], samples = smp,
                                  subclass = factor(li$label, levels = present),
                                  times = times, method = smeth, alpha = sim$alpha %||% 1)
    })
    bulk <- do.call(cbind, cols)
    colnames(bulk) <- rownames(kc$counts)
    smp_counts <- kc$counts * times
  } else if (identical(mode, "generated")) {
    g <- sim$generated %||% list()
    present <- states[colSums(kc$counts) > 0]
    pooled <- colSums(kc$counts)[present]
    # generate_samples() only reads $subclass_table from its object
    smp <- cellGeometry::generate_samples(list(subclass_table = pooled),
                                          n = g$n %||% 30,
                                          equal_sample = isTRUE(g$equal_sample %||% TRUE),
                                          method = g$method %||% "unif",
                                          alpha = g$alpha %||% 1.5,
                                          zero_fraction = g$zero_fraction %||% 0)
    smp <- smp[rowSums(smp) > 0, , drop = FALSE]
    bulk <- cellGeometry::simulate_bulk(counts[, lab$cell, drop = FALSE], samples = smp,
                                        subclass = factor(lab$label, levels = present),
                                        times = times, method = smeth, alpha = sim$alpha %||% 1)
    smp_counts <- matrix(0L, nrow(smp), length(states), dimnames = list(rownames(smp), states))
    smp_counts[, colnames(smp)] <- smp * times
  } else stop("bulk: simulate.samples must be 'observed' or 'generated', not '", mode, "'")

  bulk <- as.matrix(bulk); storage.mode(bulk) <- "double"
  truth <- renorm_cols(t(smp_counts)[states, colnames(bulk), drop = FALSE], total = 1)
  summ <- tibble::tibble(sample = colnames(bulk), kind = paste0("pseudobulk_", mode),
                         n_cells = as.integer(rowSums(smp_counts[colnames(bulk), , drop = FALSE])),
                         library_size = colSums(bulk),
                         n_states_present = colSums(truth > 0))
  say(sprintf("pseudobulk[%s]: %d genes x %d samples; median %d cells and %.1fM counts per sample",
              mode, nrow(bulk), ncol(bulk), as.integer(stats::median(summ$n_cells)),
              stats::median(summ$library_size) / 1e6))
  list(bulk = bulk, truth = truth, summary = summ, sample_counts = smp_counts)
}

#' Read a genes x samples bulk matrix; optionally strip an ID prefix
#' (e.g. "ENSG00000000003_TSPAN6" -> "TSPAN6") and sum duplicate symbols.
read_bulk_counts <- function(path, strip_prefix = NULL) {
  m <- read_matrix(path)
  storage.mode(m) <- "double"
  if (!is.null(strip_prefix) && nzchar(strip_prefix)) {
    g <- sub(strip_prefix, "", rownames(m))
    if (anyDuplicated(g)) {
      say("bulk: ", sum(duplicated(g)), " duplicated symbols after stripping -- summed")
      m <- rowsum(m, g)
    } else rownames(m) <- g
  }
  if (any(abs(m - round(m)) > 1e-8))
    warning("bulk: values are not integer counts (TPM/CPM?). cellGeometry's count_space ",
            "assumes counts; scale-free metrics are unaffected but report it.")
  m
}

#' Real bulk + truth from the paired single-cell samples.
#' @param bulk       genes x samples matrix (read_bulk_counts())
#' @param sample_map named character, bulk sample -> single-cell sample
#'                   (NULL: identical names; columns without a match are dropped)
real_bulk_truth <- function(bulk, labels, states, opt, sample_map = NULL, atlas_genes = NULL) {
  .check_scope(opt)
  kc <- kept_label_counts(labels, states, opt$min_cells_per_sample %||% 200)
  map <- if (length(sample_map)) unlist(sample_map) else
    stats::setNames(colnames(bulk), colnames(bulk))
  map <- map[names(map) %in% colnames(bulk) & map %in% rownames(kc$counts)]
  if (!length(map))
    stop("bulk: no bulk column matches a single-cell sample with enough kept cells. ",
         "Bulk columns: ", paste(utils::head(colnames(bulk), 10), collapse = ", "),
         "; single-cell samples: ", paste(utils::head(rownames(kc$counts), 10), collapse = ", "),
         ". Set bulk.sample_map in the context.")
  unmatched <- setdiff(colnames(bulk), names(map))
  if (length(unmatched)) say("bulk: ", length(unmatched), " bulk column(s) without a paired sample dropped")
  bulk <- .restrict_genes(bulk[, names(map), drop = FALSE], atlas_genes, opt, "bulk")
  cnt <- kc$counts[unname(map), , drop = FALSE]
  rownames(cnt) <- names(map)
  truth <- renorm_cols(t(cnt)[states, , drop = FALSE], total = 1)
  summ <- tibble::tibble(sample = names(map), sc_sample = unname(map), kind = "bulk",
                         n_cells = as.integer(rowSums(cnt)), library_size = colSums(bulk),
                         n_states_present = colSums(truth > 0))
  say(sprintf("bulk[real]: %d genes x %d paired samples", nrow(bulk), ncol(bulk)))
  list(bulk = bulk, truth = truth, summary = summ, sample_counts = cnt)
}

#' Across-sample spread of each state's truth -- per-state R^2 means little
#' for a state that barely varies between samples.
truth_spread <- function(truth) {
  tibble::tibble(state = rownames(truth),
                 mean = rowMeans(truth), sd = apply(truth, 1, stats::sd),
                 min = apply(truth, 1, min), max = apply(truth, 1, max),
                 n_samples_present = rowSums(truth > 0))
}
