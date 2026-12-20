# Sanity check: deconvolve each held-out unit's own pseudo-bulk (summed counts of
# its single cells; iMGL per replicate sample, breast per tumour) with that fold's
# saved raw signature and the same real-bulk settings. If this recovers the
# single-cell truth while the real bulk does not, the gap is bulk vs single-cell
# mismatch, not the signature or the solver.
# Usage (R): W <- "<work folder>"; DS <- "imgl"; DEPTHS <- c("depth1","depth2"); source(...)
suppressPackageStartupMessages({ library(Seurat); library(tidyverse); library(Matrix) })
REPO <- file.path(W, "repos/Deconv2sc"); B <- file.path(REPO, "R/Deconv2sc/benchmark/compass")
source(file.path(B, "scripts/census_benchmark.R")); source_pipeline(REPO); stopifnot(exists("sync_markers_to_bulk"))
method_opt <- yaml::read_yaml(file.path(B, "methods/compass.yml")); scoring <- yaml::read_yaml(file.path(B, "steps/scoring.yml"))
cfg <- list(imgl = list(sc = "data/imgl/imgl_seurat.rds", unit = "condition", sample = "sample"),
            brca = list(sc = "data/brca/brca_seurat.rds", unit = "patient", sample = "patient"))[[DS]]
O <- file.path(W, "census_run/thesis", DS)
so <- readRDS(file.path(W, cfg$sc)); X <- LayerData(so, layer = "counts"); md <- so@meta.data; rm(so); invisible(gc())
truth <- read_csv(file.path(O, "truth.csv"), show_col_types = FALSE)
units <- list.dirs(file.path(O, "folds"), recursive = FALSE, full.names = FALSE)
res <- list()
for (u in units) for (d in DEPTHS) {
  mkf <- file.path(O, "folds", u, d, "raw", "markers.rds"); if (!file.exists(mkf)) next
  cells <- rownames(md)[md[[cfg$unit]] == u]
  pb <- sapply(split(cells, md[cells, cfg$sample]), function(cs) Matrix::rowSums(X[, cs, drop = FALSE]))
  if (ncol(pb) == 1) pb <- cbind(pb, `__dup` = pb[, 1])
  fd <- file.path(O, "pseudobulk_check", u, d); dir.create(fd, recursive = TRUE, showWarnings = FALSE)
  ok <- tryCatch({ run_compass_fit(pb, mkf, method_opt, "bulk", scoring, fd, resolution = d); TRUE }, error = function(e) FALSE)
  if (!ok) next
  x <- as.matrix(read.csv(file.path(fd, "compass/cell_counts.csv"), row.names = 1, check.names = FALSE))
  x <- x[!grepl("__dup$", rownames(x)), , drop = FALSE]; e <- sweep(x, 1, rowSums(x), "/")
  res[[length(res) + 1]] <- as.data.frame(e) |> rownames_to_column("sample") |> pivot_longer(-sample, names_to = "state", values_to = "est") |>
    mutate(unit = u, depth = d)
}
est <- bind_rows(res)
states <- truth |> filter(depth %in% DEPTHS) |> distinct(depth, state)
dd <- est |> distinct(unit, sample, depth) |> inner_join(states, by = "depth", relationship = "many-to-many") |>
  left_join(est, by = c("unit", "sample", "depth", "state")) |> left_join(truth |> select(unit, depth, state, prop), by = c("unit", "depth", "state")) |>
  mutate(est = replace_na(est, 0), prop = replace_na(prop, 0))
r2 <- function(t, e) 1 - sum((t - e)^2) / sum((t - mean(t))^2)
s <- dd |> group_by(depth) |> summarise(n = n_distinct(sample), r2 = r2(prop, est), pearson = cor(prop, est), rmse_pp = 100 * sqrt(mean((prop - est)^2)), .groups = "drop") |>
  mutate(dataset = DS, bulk = "own pseudo-bulk", .before = 1)
write_csv(s, file.path(W, "census_run/results", paste0(DS, "_pseudobulk_check.csv"))); write_csv(dd, file.path(O, "pseudobulk_check_long.csv"))
print(as.data.frame(s |> mutate(across(where(is.double), ~ round(.x, 3)))))
