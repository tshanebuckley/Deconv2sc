# Ding real bulk: raw depth1/depth2 signatures restricted to TCM blood states
# with at least MIN_CELLS reference cells (counted at that depth), same truth,
# same real-bulk qqmap fit. Truth is NOT relabelled: 10x cells labelled into a
# dropped state stay in the truth and count against the fit.
# Usage (R): W <- "<work folder>"; MIN_CELLS <- c(10, 20); source("run_ding_mincells.R")
suppressPackageStartupMessages({ library(Seurat); library(tidyverse) })
REPO <- file.path(W, "repos/Deconv2sc"); B <- file.path(REPO, "R/Deconv2sc/benchmark/compass"); DR <- file.path(REPO, "R/Deconv2sc")
source(file.path(B, "scripts/census_benchmark.R")); source_pipeline(REPO)
source(file.path(DR, "R/resolution.R")); source(file.path(B, "scripts/score_tree_vs_raw.R"))
if (!exists("MIN_CELLS")) MIN_CELLS <- c(10, 20)
BLOOD <- c("PBMC", "Blood"); context_filter <- function(cancer) list(CancerType = BLOOD)
method_opt <- yaml::read_yaml(file.path(B, "methods/compass.yml")); method_opt$markers$cores <- 1
stopifnot(method_opt$deconvolve$convert_bulk == "qqmap")
scoring <- yaml::read_yaml(file.path(B, "steps/scoring.yml"))
K <- "DING"; D <- file.path(W, "data/ding_pbmc"); OUT <- file.path(W, "census_run/ding")
bulk <- read.delim(file.path(D, "ding_pbmc_bulk_tpm.tsv"), check.names = FALSE)
g <- sub("^ENSG[0-9.]+_", "", bulk$gene); bulk <- as.matrix(bulk[, c("PBMC1", "PBMC2")]); bulk <- rowsum(bulk, g)
ref <- read_tsv(file.path(OUT, "label", "reference_summary.tsv"), show_col_types = FALSE) |> filter(in_reference)
n_at <- list(depth2 = setNames(ref$n_reference, ref$state),
             depth1 = tapply(ref$n_reference, parent_state(ref$state), sum))
full <- readRDS("/home/tsb/claude-science/data/tcm/merged/merged.rds")
atlas <- subset(full, cells = colnames(full)[full$CancerType %in% BLOOD]); rm(full); invisible(gc())
truths <- list(`conf >= 0.5 (kept)` = readRDS(file.path(OUT, "truth.rds")),
               `all gate-passed, labelled` = readRDS(file.path(OUT, "truth_all_gated.rds")))
res <- list()
for (m in MIN_CELLS) for (d in c("depth1", "depth2")) {
  states <- names(n_at[[d]])[n_at[[d]] >= m]
  fd <- file.path(OUT, paste0("fit_min", m), d); dir.create(fd, showWarnings = FALSE, recursive = TRUE)
  fy <- file.path(fd, "filters.yaml"); yaml::write_yaml(c(context_filter(K), setNames(list(states), paste0("resolution_", d))), fy)
  mk <- do.call(build_cell_markers, c(list(sobj.file = atlas, label = paste0("resolution_", d), filters.file = fy), method_opt$markers))
  saveRDS(mk, file.path(fd, "markers_raw.rds"))
  fit <- run_compass_fit(bulk, file.path(fd, "markers_raw.rds"), method_opt, "bulk", scoring, fd, resolution = d)
  fit$fit <- NULL; saveRDS(fit, file.path(fd, "fit.rds"))
  est <- read_props(fd)
  for (tn in names(truths)) res[[length(res) + 1]] <- score_props(est, truths[[tn]][[d]], paste("raw", d)) |>
    mutate(min_cells = m, states_dropped = length(n_at[[d]]) - length(states), truth = tn)
  cat("min", m, d, "done:", length(states), "states\n")
}
# the unfiltered fits (min 1) for comparison
for (d in c("depth1", "depth2")) { est <- read_props(file.path(OUT, "fit", d))
  for (tn in names(truths)) res[[length(res) + 1]] <- score_props(est, truths[[tn]][[d]], paste("raw", d)) |>
    mutate(min_cells = 1, states_dropped = 0L, truth = tn) }
out <- bind_rows(res) |> arrange(truth, fit, min_cells)
write_csv(out, file.path(W, "census_run/results/ding_mincells_scores.csv")); print(as.data.frame(out))
