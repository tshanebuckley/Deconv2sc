# Real paired bulk: Ding et al. 2020 PBMC (GSE132044). The same aliquots were
# profiled by 10x and bulk RNA-seq (TPM). Truth = ProjecTILs labels of the 10x
# T cells against TCM peripheral blood (CancerType PBMC or Blood: healthy donors
# and uninvolved-normal blood).
# Signatures: raw depth1, raw depth2 and the tree, all from that TCM context;
# each deconvolves the real bulk with the real-bulk settings + qqmap.
# Usage (R): W <- "<work folder>"; source("run_ding_paired.R")
suppressPackageStartupMessages({ library(Seurat); library(tidyverse) })
REPO <- file.path(W, "repos/Deconv2sc"); B <- file.path(REPO, "R/Deconv2sc/benchmark/compass"); DR <- file.path(REPO, "R/Deconv2sc")
source(file.path(B, "scripts/census_benchmark.R")); source_pipeline(REPO)
source(file.path(DR, "R/resolution.R")); source(file.path(DR, "prototypes/auto_resolution.R")); source(file.path(B, "scripts/tree_signature.R"))
# TCM codes healthy/normal samples as TissueType "Healthy donor" / "Uninvolved normal tissue"
# with the tissue itself ("PBMC", "Blood") in CancerType
BLOOD <- c("PBMC", "Blood")
context_filter <- function(cancer) list(CancerType = BLOOD)       # overrides the tumour context for this run
lt_opt <- yaml::read_yaml(file.path(B, "steps/label_transfer.yml"))
lt_opt$gate$scgate_db <- file.path(W, "scgate_db"); lt_opt$projection$ncores <- 1; lt_opt$reference$min_cells_per_state <- 1
method_opt <- yaml::read_yaml(file.path(B, "methods/compass.yml")); method_opt$markers$cores <- 1
stopifnot(method_opt$deconvolve$convert_bulk == "qqmap")
scoring <- yaml::read_yaml(file.path(B, "steps/scoring.yml"))
K <- "DING"; D <- file.path(W, "data/ding_pbmc"); OUT <- file.path(W, "census_run/ding"); PULL <- file.path(OUT, "pull")
dir.create(PULL, showWarnings = FALSE, recursive = TRUE)
# query in the shape label_cancer() expects
q <- readRDS(file.path(D, "ding_pbmc_10x.rds")); q$lineage_census <- NA_character_; q$dataset_id <- q$experiment
saveRDS(q, file.path(PULL, paste0(K, "_census.rds"))); rm(q)
bulk <- read.delim(file.path(D, "ding_pbmc_bulk_tpm.tsv"), check.names = FALSE)
g <- sub("^ENSG[0-9.]+_", "", bulk$gene); bulk <- as.matrix(bulk[, c("PBMC1", "PBMC2")]); bulk <- rowsum(bulk, g)
full <- readRDS("/home/tsb/claude-science/data/tcm/merged/merged.rds")
atlas <- subset(full, cells = colnames(full)[full$CancerType %in% BLOOD]); rm(full); invisible(gc())
cat("TCM blood cells:", ncol(atlas), "\n"); print(table(atlas$CancerType, atlas$lineage))
if (!file.exists(file.path(OUT, "fit", "depth2", "fit.rds"))) {   # truth and raw fits already done: skip
  # 1. truth: depth2 labels per experiment (projection per experiment)
  lab <- label_cancer(atlas, K, PULL, file.path(OUT, "label"), lt_opt, res_col = "resolution_depth2", sample_col = "experiment")
  truth2 <- lab |> filter(kept) |> count(sample, depth2) |> pivot_wider(names_from = depth2, values_from = n, values_fill = 0) |> column_to_rownames("sample") |> as.matrix()
  truth1 <- t(rowsum(t(truth2), parent_state(colnames(truth2))))
  saveRDS(list(depth1 = truth1, depth2 = truth2), file.path(OUT, "truth.rds"))
  # 2. raw depth1 / depth2 signatures on the blood context, real-bulk fit with qqmap
  for (d in c("depth1", "depth2")) {
    fd <- file.path(OUT, "fit", d); dir.create(fd, showWarnings = FALSE, recursive = TRUE)
    st2 <- readLines(file.path(OUT, "label", "states_depth2.txt")); states <- if (d == "depth2") st2 else unique(parent_state(st2))
    fy <- file.path(fd, "filters.yaml"); yaml::write_yaml(c(context_filter(K), setNames(list(states), paste0("resolution_", d))), fy)
    mk <- do.call(build_cell_markers, c(list(sobj.file = atlas, label = paste0("resolution_", d), filters.file = fy), method_opt$markers))
    saveRDS(mk, file.path(fd, "markers_raw.rds"))
    fit <- run_compass_fit(bulk, file.path(fd, "markers_raw.rds"), method_opt, "bulk", scoring, fd, resolution = d)
    fit$fit <- NULL; saveRDS(fit, file.path(fd, "fit.rds")); cat(d, "fit done\n")
  }
}
# 3. tree on the blood context (search on TCM, relabel the 10x cells, then the real-bulk fit)
tree_cancer(atlas, K, PULL, file.path(OUT, "tree"), lt_opt, method_opt, scoring, sample_col = "experiment")
tf <- file.path(OUT, "tree", "fit_bulk"); dir.create(tf, showWarnings = FALSE)
fit <- run_compass_fit(bulk, file.path(OUT, "tree", "fit", "markers_raw.rds"), method_opt, "bulk", scoring, tf, resolution = "tree")
fit$fit <- NULL; saveRDS(fit, file.path(tf, "fit.rds")); cat("tree bulk fit done\n")
