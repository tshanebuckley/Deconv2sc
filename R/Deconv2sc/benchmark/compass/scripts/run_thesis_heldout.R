# Held-out deconvolution of real bulk for the thesis datasets.
#   imgl: leave-one-condition-out (10 conditions). Reference = cells of the
#         other 9 conditions; bulk = that condition's replicates (TPM); truth =
#         the held-out condition's single-cell state proportions.
#   brca: leave-one-patient-out on the 24 tumours with bulk (raw counts).
# Depths: imgl clusters at resolution 0.2/0.4/0.8; brca celltype_major/minor/
# subset. Variants: raw signature, and gentle trim (co-expression < 0.8, all
# states kept). Reference subsampled to at most MAX_PER_STATE cells per state
# (signatures are state means). COMPASS real-bulk settings + qqmap; the fixed
# deconvolve() keeps the trimmed gene set. Resumable: a finished fold/depth/
# variant is skipped. Estimates to census_run/thesis/<ds>/estimates.csv.
# Usage (R): W <- "<work folder>"; DS <- "imgl"; source("run_thesis_heldout.R")
suppressPackageStartupMessages({ library(Seurat); library(tidyverse); library(cellGeometry) })
REPO <- file.path(W, "repos/Deconv2sc"); B <- file.path(REPO, "R/Deconv2sc/benchmark/compass"); DR <- file.path(REPO, "R/Deconv2sc")
source(file.path(B, "scripts/census_benchmark.R")); source_pipeline(REPO)
source(file.path(DR, "R/markers.R"))
stopifnot(exists("sync_markers_to_bulk"))   # the fixed deconvolve()
if (!exists("MAX_PER_STATE")) MAX_PER_STATE <- 1000
method_opt <- yaml::read_yaml(file.path(B, "methods/compass.yml")); stopifnot(method_opt$deconvolve$convert_bulk == "qqmap")
scoring <- yaml::read_yaml(file.path(B, "steps/scoring.yml"))
cfg <- list(
  imgl = list(sc = "data/imgl/imgl_seurat.rds", bulk = "data/imgl/imgl_bulk_tpm.tsv", unit = "condition",
              depths = c(depth1 = "depth1", depth2 = "depth2", depth3 = "depth3"),
              bulk_unit = function(cols) sub("_rep[0-9]+$", "", cols)),
  brca = list(sc = "data/brca/brca_seurat.rds", bulk = "data/brca/brca_bulk_counts.tsv", unit = "patient",
              depths = c(depth1 = "celltype_major", depth2 = "celltype_minor", depth3 = "celltype_subset"),
              bulk_unit = function(cols) cols))[[DS]]
OUT <- file.path(W, "census_run/thesis", DS); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
so <- readRDS(file.path(W, cfg$sc)); so <- DietSeurat(so, layers = "counts", assays = "RNA"); invisible(gc())
md <- so@meta.data
bulk <- as.matrix(read.delim(file.path(W, cfg$bulk), row.names = 1, check.names = FALSE))
units <- intersect(unique(cfg$bulk_unit(colnames(bulk))), unique(md[[cfg$unit]]))
cat(DS, ": held-out units", length(units), "\n")
# truth: held-out single-cell proportions per unit and depth
truth <- imap_dfr(cfg$depths, function(lab, d) md |> count(unit = .data[[cfg$unit]], state = .data[[lab]]) |>
  group_by(unit) |> mutate(prop = n / sum(n)) |> ungroup() |> mutate(depth = d))
write_csv(truth, file.path(OUT, "truth.csv"))
set.seed(1)
for (u in units) for (d in names(cfg$depths)) {
  lab <- cfg$depths[[d]]; fd0 <- file.path(OUT, "folds", u, d)
  if (all(file.exists(file.path(fd0, c("raw", "trim0.8"), "est.csv")))) next
  dir.create(fd0, recursive = TRUE, showWarnings = FALSE)
  ref <- md |> rownames_to_column("cell") |> filter(.data[[cfg$unit]] != u) |>
    group_by(state = .data[[lab]]) |> slice_sample(n = MAX_PER_STATE) |> ungroup()
  mk <- build_cell_markers(subset(so, cells = ref$cell), label = lab, cores = 1, verbose = FALSE)
  tr <- trim_coexp(mk, threshold = 0.8)
  sigs <- list(raw = mk, trim0.8 = apply_marker_set(mk, tr))
  bu <- bulk[, cfg$bulk_unit(colnames(bulk)) == u, drop = FALSE]
  # cellGeometry's comp_check() fails on a one-sample test matrix (numeric(ncol(test))
  # on a dropped dimension): fit a duplicated column and keep the first copy; the
  # qqmap quantiles of two identical samples equal those of one
  if (ncol(bu) == 1) bu <- cbind(bu, `__dup` = bu[, 1])
  for (v in names(sigs)) {
    fd <- file.path(fd0, v); dir.create(fd, showWarnings = FALSE)
    saveRDS(sigs[[v]], file.path(fd, "markers.rds"))
    ok <- tryCatch({
      fit <- run_compass_fit(bu, file.path(fd, "markers.rds"), method_opt, "bulk", scoring, fd, resolution = d)
      TRUE }, error = function(e) { writeLines(conditionMessage(e), file.path(fd, "FAILED.txt")); FALSE })
    if (!ok) next
    x <- read.csv(file.path(fd, "compass/cell_counts.csv"), row.names = 1, check.names = FALSE)
    est <- as.data.frame(t(apply(as.matrix(x), 1, function(r) r / max(sum(r), 1e-300))))   # rows = bulk samples
    est |> rownames_to_column("bulk_sample") |> filter(!grepl("__dup$", bulk_sample)) |> pivot_longer(-bulk_sample, names_to = "state", values_to = "est") |>
      mutate(unit = u, depth = d, variant = v, n_genes = length(unique(unlist(sigs[[v]]$geneset))), n_ref_cells = nrow(ref)) |>
      write_csv(file.path(fd, "est.csv"))
  }
  cat(format(Sys.time(), "%H:%M"), DS, u, d, "done\n")
}
est <- list.files(file.path(OUT, "folds"), "est.csv", recursive = TRUE, full.names = TRUE) |> map_dfr(read_csv, show_col_types = FALSE) |> filter(!grepl("__dup$", bulk_sample))
write_csv(est, file.path(OUT, "estimates.csv"))
fails <- list.files(file.path(OUT, "folds"), "FAILED.txt", recursive = TRUE)
cat("estimates:", nrow(est), "rows; failed fits:", length(fails), "\n"); if (length(fails)) print(fails)
