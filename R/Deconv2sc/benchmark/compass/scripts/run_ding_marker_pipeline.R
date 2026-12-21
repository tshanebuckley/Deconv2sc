# Ding real bulk: raw signature vs the same signature after marker_pipeline()
# (Otsu co-expression trim + low-expression drop, defaults), for raw depth1,
# raw depth2 and the tree. Same bulk, qqmap fit settings and truth as before.
# Tree estimates (raw and pipeline alike) are summed to each node's majority
# TCM depth1 label and scored against the 10x depth1 truth.
# Usage (R): W <- "<work folder>"; source("run_ding_marker_pipeline.R")
suppressPackageStartupMessages(library(tidyverse))
REPO <- file.path(W, "repos/Deconv2sc"); B <- file.path(REPO, "R/Deconv2sc/benchmark/compass"); DR <- file.path(REPO, "R/Deconv2sc")
source(file.path(B, "scripts/census_benchmark.R")); source_pipeline(REPO)
source(file.path(DR, "R/markers.R")); source(file.path(B, "scripts/score_tree_vs_raw.R"))
method_opt <- yaml::read_yaml(file.path(B, "methods/compass.yml")); stopifnot(method_opt$deconvolve$convert_bulk == "qqmap")
scoring <- yaml::read_yaml(file.path(B, "steps/scoring.yml"))
OUT <- file.path(W, "census_run/ding"); D <- file.path(W, "data/ding_pbmc")
bulk <- read.delim(file.path(D, "ding_pbmc_bulk_tpm.tsv"), check.names = FALSE)
g <- sub("^ENSG[0-9.]+_", "", bulk$gene); bulk <- as.matrix(bulk[, c("PBMC1", "PBMC2")]); bulk <- rowsum(bulk, g)
truths <- list(`conf >= 0.5 (kept)` = readRDS(file.path(OUT, "truth.rds")),
               `all gate-passed, labelled` = readRDS(file.path(OUT, "truth_all_gated.rds")))
maj <- read_csv(file.path(OUT, "tree", "node_depth1_majority.csv"), show_col_types = FALSE)
sigs <- list(depth1 = file.path(OUT, "fit/depth1"), depth2 = file.path(OUT, "fit/depth2"), tree = file.path(OUT, "tree/fit"))
res <- list(); info <- list()
for (s in names(sigs)) {
  mk <- readRDS(file.path(sigs[[s]], "markers_raw.rds"))
  pd <- file.path(OUT, "marker_pipeline", s); dir.create(pd, showWarnings = FALSE, recursive = TRUE)
  pipe <- marker_pipeline(mk, out_dir = pd, prefix = paste0("markers_", s), format = "png")
  saveRDS(pipe, file.path(pd, "marker_pipeline.rds")); saveRDS(pipe$mk_deconv, file.path(pd, "markers_sm.rds"))
  info[[s]] <- tibble(signature = s, states_raw = ncol(mk$genemeans), states_sm = ncol(pipe$mk_deconv$genemeans),
                      genes_raw = length(unique(unlist(mk$geneset))), genes_sm = length(unique(unlist(pipe$mk_deconv$geneset))),
                      coexp_threshold = pipe$coexp_threshold, low_expr_cutoff = pipe$low_expr_cutoff,
                      dropped = paste(pipe$dropped, collapse = "; "))
  fd <- file.path(pd, "fit")
  fit <- run_compass_fit(bulk, file.path(pd, "markers_sm.rds"), method_opt, "bulk", scoring, fd, resolution = s)
  fit$fit <- NULL; saveRDS(fit, file.path(fd, "fit.rds"))
  raw_dir <- if (s == "tree") file.path(OUT, "tree/fit_bulk") else sigs[[s]]
  for (v in c("raw", "marker pipeline")) {
    est <- read_props(if (v == "raw") raw_dir else fd)
    d <- if (s == "depth2") "depth2" else "depth1"
    if (s == "tree") { gg <- maj$depth1_majority[match(rownames(est), maj$node)]; stopifnot(!anyNA(gg)); est <- rowsum(est, gg) }
    for (tn in names(truths)) res[[length(res) + 1]] <- score_props(est, truths[[tn]][[d]], paste(s, v)) |>
      mutate(signature = s, version = v, truth = tn)
  }
  cat(s, "done\n")
}
info <- bind_rows(info); out <- bind_rows(res)
write_csv(info, file.path(W, "census_run/results/ding_marker_pipeline_info.csv"))
write_csv(out, file.path(W, "census_run/results/ding_marker_pipeline_scores.csv"))
print(as.data.frame(info)); print(as.data.frame(out |> select(truth, signature, version, states_signature, r2_prop, rmse_pp, pct_absent)))
