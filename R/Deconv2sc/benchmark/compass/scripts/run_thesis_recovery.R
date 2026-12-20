# Single-cell recovery from held-out deconvolution estimates.
# For each held-out unit, depth (depth1, depth2) and signature variant, sample
# N_CELLS reference cells (never from the held-out unit) in the estimated state
# proportions, and compare with two baselines sampled the same way:
#   oracle  the held-out unit's true single-cell proportions
#   naive   the reference's overall proportions (no deconvolution)
# Metrics:
#   bulk_pearson   log1p CPM of the sampled cells' pseudo-bulk vs the unit's real
#                  bulk (log1p TPM or CPM), Pearson over genes expressed in both
#   state_mean_r   per-state mean log-normalised expression, sampled vs held-out
#                  real cells, Pearson over the top variable genes, averaged over
#                  states present in both (weighted by real cell count)
#   cov_rel_err    ||cov(sampled) - cov(real)||_F / ||cov(real)||_F over the same
#                  genes (gene-gene covariance preservation)
#   comp_tvd       total variation distance between sampled and real state
#                  proportions
# Usage (R): W <- "<work folder>"; DS <- "imgl"; source("run_thesis_recovery.R")
suppressPackageStartupMessages({ library(Seurat); library(tidyverse); library(Matrix) })
if (!exists("N_CELLS")) N_CELLS <- 2000
if (!exists("N_GENES")) N_GENES <- 500
cfg <- list(
  imgl = list(sc = "data/imgl/imgl_seurat.rds", bulk = "data/imgl/imgl_bulk_tpm.tsv", unit = "condition",
              depths = c(depth1 = "depth1", depth2 = "depth2"), bulk_unit = function(cols) sub("_rep[0-9]+$", "", cols)),
  brca = list(sc = "data/brca/brca_seurat.rds", bulk = "data/brca/brca_bulk_counts.tsv", unit = "patient",
              depths = c(depth1 = "celltype_major", depth2 = "celltype_minor"), bulk_unit = function(cols) cols))[[DS]]
O <- file.path(W, "census_run/thesis", DS)
so <- readRDS(file.path(W, cfg$sc)); so <- DietSeurat(so, layers = "counts", assays = "RNA"); invisible(gc())
X <- LayerData(so, layer = "counts"); md <- so@meta.data; rm(so); invisible(gc())
bulk <- as.matrix(read.delim(file.path(W, cfg$bulk), row.names = 1, check.names = FALSE))
est <- read_csv(file.path(O, "estimates.csv"), show_col_types = FALSE) |> filter(!grepl("__dup$", bulk_sample), depth %in% names(cfg$depths))
lognorm <- function(m) { s <- colSums(m); s[s == 0] <- 1; log1p(t(t(m) / s) * 1e4) }
# top variable genes across all cells (log-normalised), from a 20k-cell subsample
set.seed(1); sub <- sample(ncol(X), min(20000, ncol(X)))
ln <- lognorm(X[, sub]); mu <- Matrix::rowMeans(ln); v <- Matrix::rowMeans(ln^2) - mu^2
hv <- names(sort(v[mu > 0.1], decreasing = TRUE))[seq_len(N_GENES)]; rm(ln); invisible(gc())
sample_cells <- function(pool, p, n) {           # pool: data.frame(cell, state); p: named proportions
  p <- p[names(p) %in% pool$state & p > 0]; p <- p / sum(p)
  k <- as.vector(rmultinom(1, n, p)); names(k) <- names(p)
  unlist(map2(names(k), k, function(s, m) { cs <- pool$cell[pool$state == s]; if (m == 0) character() else cs[sample.int(length(cs), m, replace = TRUE)] }))
}
metrics <- function(cells, real_cells, lab, bulk_cols) {
  pb <- Matrix::rowSums(X[, cells, drop = FALSE]); pb <- log1p(pb / sum(pb) * 1e6)
  g <- intersect(names(pb), rownames(bulk))
  bk <- log1p(t(t(bulk[g, bulk_cols, drop = FALSE]) / colSums(bulk[g, bulk_cols, drop = FALSE])) * 1e6)
  keep <- (pb[g] > 0) | (rowMeans(bk) > 0)
  bulk_r <- mean(apply(bk[keep, , drop = FALSE], 2, function(b) cor(pb[g][keep], b)))
  ls <- as.matrix(lognorm(X[hv, cells, drop = FALSE])); lr <- as.matrix(lognorm(X[hv, real_cells, drop = FALSE]))
  ss <- md[cells, lab]; sr <- md[real_cells, lab]; common <- intersect(unique(ss), unique(sr))
  w <- table(sr)[common]
  st_r <- if (length(common)) weighted.mean(sapply(common, function(s) {
    a <- rowMeans(ls[, ss == s, drop = FALSE]); b <- rowMeans(lr[, sr == s, drop = FALSE]); suppressWarnings(cor(a, b)) }), w, na.rm = TRUE) else NA
  cr <- cov(t(lr)); cs <- cov(t(ls))
  ps <- prop.table(table(factor(ss, levels = union(ss, sr)))); pr <- prop.table(table(factor(sr, levels = union(ss, sr))))
  tibble(bulk_pearson = bulk_r, state_mean_r = st_r, cov_rel_err = norm(cs - cr, "F") / norm(cr, "F"), comp_tvd = 0.5 * sum(abs(ps - pr)))
}
units <- unique(est$unit); res <- list(); set.seed(2)
for (u in units) for (d in names(cfg$depths)) {
  lab <- cfg$depths[[d]]
  real <- rownames(md)[md[[cfg$unit]] == u]; if (length(real) > 3000) real <- sample(real, 3000)
  pool <- tibble(cell = rownames(md), state = md[[lab]], unit = md[[cfg$unit]]) |> filter(unit != u)
  bcols <- colnames(bulk)[cfg$bulk_unit(colnames(bulk)) == u]
  p_true <- prop.table(table(md[[lab]][md[[cfg$unit]] == u])); p_true <- setNames(as.numeric(p_true), names(p_true))
  p_ref <- prop.table(table(pool$state)); p_ref <- setNames(as.numeric(p_ref), names(p_ref))
  arms <- list(oracle = p_true, naive = p_ref)
  for (v in unique(est$variant)) {
    e <- est |> filter(unit == u, depth == d, variant == v) |> group_by(state) |> summarise(p = mean(est), .groups = "drop")
    if (nrow(e)) arms[[paste0("deconv_", v)]] <- setNames(e$p, e$state)
  }
  for (a in names(arms)) res[[length(res) + 1]] <- metrics(sample_cells(pool, arms[[a]], N_CELLS), real, lab, bcols) |>
    mutate(unit = u, depth = d, arm = a, .before = 1)
  cat(format(Sys.time(), "%H:%M"), DS, u, d, "done\n")
}
res <- bind_rows(res); write_csv(res, file.path(O, "recovery_per_unit.csv"))
summ <- res |> group_by(depth, arm) |> summarise(across(c(bulk_pearson, state_mean_r, cov_rel_err, comp_tvd), \(x) mean(x, na.rm = TRUE)), n_units = n(), .groups = "drop")
write_csv(summ, file.path(W, "census_run/results", paste0(DS, "_recovery.csv")))
print(as.data.frame(summ |> mutate(across(where(is.double), ~ round(.x, 3)))))
