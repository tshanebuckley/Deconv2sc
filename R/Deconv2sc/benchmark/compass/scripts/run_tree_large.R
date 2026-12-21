# Tree signature on the large 10x cancers, then raw depth1/depth2 refits with
# the qqmap bulk calibration (compass.yml default) for a like-for-like score.
# Usage (R): W <- "<work folder>"; source("run_tree_large.R")
# Writes census_run/tree_large/<cancer>/ and census_run/calib_large/<cancer>/,
# and appends one row per step to census_run/tree_large/log.tsv.
suppressPackageStartupMessages({ library(Seurat); library(tidyverse) })
REPO <- file.path(W, "repos/Deconv2sc"); B <- file.path(REPO, "R/Deconv2sc/benchmark/compass"); DR <- file.path(REPO, "R/Deconv2sc")
source(file.path(B, "scripts/census_benchmark.R")); source_pipeline(REPO)
source(file.path(DR, "R/resolution.R")); source(file.path(DR, "prototypes/auto_resolution.R")); source(file.path(B, "scripts/tree_signature.R"))
lt_opt <- yaml::read_yaml(file.path(B, "steps/label_transfer.yml"))
lt_opt$gate$scgate_db <- file.path(W, "scgate_db"); lt_opt$projection$ncores <- 1; lt_opt$reference$min_cells_per_state <- 1
method_opt <- yaml::read_yaml(file.path(B, "methods/compass.yml")); method_opt$markers$cores <- 1
stopifnot(method_opt$deconvolve$convert_bulk == "qqmap")
scoring <- yaml::read_yaml(file.path(B, "steps/scoring.yml"))
CANCERS <- if (exists("CANCERS")) CANCERS else c("OV", "NSCLC", "BRCA", "CRC", "GBM")
RAW_DEPTHS <- if (exists("RAW_DEPTHS")) RAW_DEPTHS else c("depth1", "depth2")   # depth2 qqmap fits take 35-55 min each
DO_TREE <- if (exists("DO_TREE")) DO_TREE else TRUE
PULL <- c(OV = "pull", NSCLC = "pull10x", BRCA = "pull10x", CRC = "pull10x", GBM = "pull10x")
OUT <- file.path(W, "census_run/tree_large"); CAL <- file.path(W, "census_run/calib_large"); LARGE <- file.path(W, "census_run/large")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE); dir.create(CAL, showWarnings = FALSE, recursive = TRUE)
logf <- file.path(OUT, "log.tsv")
if (!file.exists(logf)) write_tsv(tibble(cancer = character(), step = character(), status = character(), minutes = double()), logf)
step <- function(k, what, expr) {
  t0 <- Sys.time()
  st <- tryCatch({ force(expr); "ok" }, error = function(e) paste("ERROR:", conditionMessage(e)))
  m <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)
  write_tsv(tibble(cancer = k, step = what, status = st, minutes = m), logf, append = TRUE)
  cat(format(Sys.time(), "[%H:%M]"), k, what, st, m, "min\n")
}
for (k in CANCERS) {
  if (DO_TREE) step(k, "tree (cluster, search, relabel, pseudo-bulk, fit)", {
    full <- readRDS("/home/tsb/claude-science/data/tcm/merged/merged.rds")
    atlas <- subset(full, cells = colnames(full)[full$CancerType == k & full$TissueType %in% TUMOUR_TISSUE]); rm(full); invisible(gc())
    res <- tree_cancer(atlas, k, file.path(W, "census_run", PULL[[k]]), file.path(OUT, k), lt_opt, method_opt, scoring)
    cat(k, ": start", res$start, "| final nodes", res$n_nodes, "| kept decisions", sum(res$decisions$kept), "\n")
    rm(atlas); invisible(gc())
  })
  for (d in RAW_DEPTHS) step(k, paste("raw", d, "qqmap refit"), {
    pb <- readRDS(file.path(LARGE, "pseudobulk", k, "pseudobulk.rds"))
    fd <- file.path(CAL, k, paste0("raw_", d)); dir.create(fd, showWarnings = FALSE, recursive = TRUE)
    invisible(capture.output(run_compass_fit(pb$bulk, file.path(LARGE, "fit", k, d, "markers_raw.rds"), method_opt, "pseudobulk", scoring, fd, resolution = d)))
  })
}
