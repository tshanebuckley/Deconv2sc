# Proportion scores for tree vs raw signatures (qqmap fits: proportions only).
# score_props(): proportion R2 (1 - SS_res/SS_tot over state x sample, truth
# padded with zeros for absent states), RMSE in percentage points, and the
# mean % of each sample's estimate on states absent from it.
suppressPackageStartupMessages(library(tidyverse))
read_props <- function(fit_dir) {
  x <- t(as.matrix(read.csv(file.path(fit_dir, "compass/cell_counts.csv"), row.names = 1, check.names = FALSE)))
  sweep(x, 2, pmax(colSums(x), 1e-300), "/")
}
score_props <- function(est, truth_counts, label) {
  tr <- t(truth_counts); tr <- sweep(tr, 2, colSums(tr), "/"); s <- colnames(tr)
  st <- union(rownames(est), rownames(tr))
  pad <- function(m) { o <- matrix(0, length(st), length(s), dimnames = list(st, s)); o[rownames(m), ] <- m[, s, drop = FALSE]; o }
  E <- pad(est) * 100; Tt <- pad(tr) * 100; absent <- !st %in% rownames(tr)
  tibble(fit = label, states_signature = nrow(est), states_truth = nrow(tr),
         r2_prop = 1 - sum((Tt - E)^2) / sum((Tt - mean(Tt))^2), rmse_pp = sqrt(mean((Tt - E)^2)),
         pct_absent = mean(colSums(E[absent, , drop = FALSE])))
}
# tree estimate and truth summed by each node's majority TCM depth1 label
to_depth1 <- function(est, truth_counts, maj) {
  g <- maj$depth1_majority[match(rownames(est), maj$node)]; stopifnot(!anyNA(g))
  tt <- t(rowsum(t(truth_counts), maj$depth1_majority[match(colnames(truth_counts), maj$node)]))
  stopifnot(all(abs(rowSums(tt) - rowSums(truth_counts)) < 1e-9))   # sample totals kept
  list(est = rowsum(est, g), truth = tt)
}
score_cancer_props <- function(k, raw = list(depth1 = NULL, depth2 = NULL), raw_pb, tree_fit, tree_dir) {
  pb <- readRDS(raw_pb); out <- list()
  for (d in names(raw)) if (!is.null(raw[[d]]) && file.exists(file.path(raw[[d]], "compass/cell_counts.csv")))
    out[[length(out) + 1]] <- score_props(read_props(raw[[d]]), pb$truth[[d]], paste("raw", d))
  if (!is.null(tree_fit) && file.exists(file.path(tree_fit, "compass/cell_counts.csv"))) {
    pt <- readRDS(file.path(tree_dir, "pseudobulk/pseudobulk.rds")); est <- read_props(tree_fit)
    out[[length(out) + 1]] <- score_props(est, pt$truth$depth2, "tree (own nodes)")
    m <- to_depth1(est, pt$truth$depth2, read_csv(file.path(tree_dir, "node_depth1_majority.csv"), show_col_types = FALSE))
    out[[length(out) + 1]] <- score_props(m$est, m$truth, "tree -> depth1 majority")
  }
  bind_rows(out) |> mutate(cancer = k, .before = 1)
}
