# Single-cell recovery for the 14 verified breast tumours (run_brca14.R): for
# each tumour, depth (major, minor) and reference (heldout = other 13 tumours,
# full = all 14, own = that tumour; raw signature, real bulk), sample N_CELLS
# cells from that reference's own pool in the estimated proportions, against
# oracle (true proportions) and naive (pool proportions) arms sampled from the
# same pool. The own pool holds the tumour's own cells, so its recovery is an
# in-sample upper bound. Metrics as in run_thesis_recovery.R.
# Usage (R): W <- "<work folder>"; source("run_brca14_recovery.R")
suppressPackageStartupMessages({ library(Seurat); library(tidyverse); library(Matrix) })
if (!exists("N_CELLS")) N_CELLS <- 2000
if (!exists("N_GENES")) N_GENES <- 500
cfg0 <- list(
  imgl = list(sc = "data/imgl/imgl_seurat.rds", bulk = "data/imgl/imgl_bulk_tpm.tsv", unit = "condition",
              depths = c(depth1 = "depth1", depth2 = "depth2"), bulk_unit = function(cols) sub("_rep[0-9]+$", "", cols)),
  brca = list(sc = "data/brca/brca_seurat.rds", bulk = "data/brca/brca_bulk_counts.tsv", unit = "patient",
              depths = c(depth1 = "celltype_major", depth2 = "celltype_minor"), bulk_unit = function(cols) cols))[[DS]]; cfg <- cfg0
DS <- "brca"; O <- file.path(W, "census_run/thesis", "brca14")
UNITS <- read_csv(file.path(O, "truth.csv"), show_col_types = FALSE)$unit |> unique()
so <- readRDS(file.path(W, cfg$sc)); so <- subset(so, cells = colnames(so)[so$patient %in% UNITS]); so <- DietSeurat(so, layers = "counts", assays = "RNA"); invisible(gc())
X <- LayerData(so, layer = "counts"); md <- so@meta.data; rm(so); invisible(gc())
bulk <- as.matrix(read.delim(file.path(W, cfg$bulk), row.names = 1, check.names = FALSE))
est <- read_csv(file.path(O, "estimates.csv"), show_col_types = FALSE) |> filter(target == "bulk", variant == "raw", ls %in% names(cfg$depths)) |> rename(depth = ls)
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
  bcols <- u
  p_true <- prop.table(table(md[[lab]][md[[cfg$unit]] == u])); p_true <- setNames(as.numeric(p_true), names(p_true))
  all <- tibble(cell = rownames(md), state = md[[lab]], unit = md[[cfg$unit]])
  pools <- list(heldout = filter(all, unit != u), full = all, own = filter(all, unit == u))
  for (r in names(pools)) {
    pool <- pools[[r]]; p_ref <- prop.table(table(pool$state)); p_ref <- setNames(as.numeric(p_ref), names(p_ref))
    e <- est |> filter(unit == u, depth == d, ref == r); if (!nrow(e)) next
    arms <- list(oracle = p_true, naive = p_ref, deconv = setNames(e$est, e$state))
    for (a in names(arms)) res[[length(res) + 1]] <- metrics(sample_cells(pool, arms[[a]], N_CELLS), real, lab, bcols) |>
      mutate(unit = u, depth = d, ref = r, arm = a, .before = 1)
  }
  cat(format(Sys.time(), "%H:%M"), u, d, "done\n")
}
res <- bind_rows(res); write_csv(res, file.path(O, "recovery_per_unit.csv"))
summ <- res |> group_by(depth, ref, arm) |> summarise(across(c(bulk_pearson, state_mean_r, cov_rel_err, comp_tvd), \(x) mean(x, na.rm = TRUE)), n_units = n(), .groups = "drop")
write_csv(summ, file.path(W, "census_run/results", "brca14_recovery.csv"))
print(as.data.frame(summ |> mutate(across(where(is.double), ~ round(.x, 3)))))
