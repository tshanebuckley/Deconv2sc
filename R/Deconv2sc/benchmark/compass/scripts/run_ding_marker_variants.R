# Ding real bulk: gentler marker-pipeline variants for raw depth1, raw depth2
# and the tree. Variants (all trim marker genes by co-expression, trim_coexp):
#   otsu_keep   Otsu threshold, no low-expression drop (every state kept)
#   t0.8_drop   co-expression threshold 0.8, low-expression drop as default
#   t0.8_keep   co-expression threshold 0.8, no drop
# Same bulk, qqmap fit and scoring as run_ding_marker_pipeline.R.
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
variants <- list(otsu_keep = list(thr = "otsu", drop = FALSE), `t0.8_drop` = list(thr = 0.8, drop = TRUE), `t0.8_keep` = list(thr = 0.8, drop = FALSE))
res <- list(); info <- list(); cosd <- list()
for (s in names(sigs)) {
  mk <- readRDS(file.path(sigs[[s]], "markers_raw.rds"))
  d <- if (s == "depth2") "depth2" else "depth1"
  for (v in names(variants)) {
    tr <- trim_coexp(mk, threshold = variants[[v]]$thr)
    if (variants[[v]]$drop) { dd <- drop_low_expr(mk, tr); mk2 <- apply_marker_set(dd$mk, dd$markers); dropped <- dd$dropped }
    else { mk2 <- apply_marker_set(mk, tr); dropped <- character() }
    no_markers <- setdiff(colnames(mk2$genemeans), names(tr)[lengths(tr) > 0])
    pd <- file.path(OUT, "marker_variants", s, v); dir.create(pd, showWarnings = FALSE, recursive = TRUE)
    saveRDS(mk2, file.path(pd, "markers_sm.rds"))
    cs <- cellGeometry::cos_similarity(mk2); od <- cs[upper.tri(cs)]
    cosd[[length(cosd) + 1]] <- tibble(signature = s, variant = v, cosine = od)
    info[[length(info) + 1]] <- tibble(signature = s, variant = v, coexp_threshold = attr(tr, "threshold"),
      states = ncol(mk2$genemeans), genes = length(unique(unlist(mk2$geneset))), median_cos = median(od), pairs_above_0.9 = sum(od > 0.9),
      n_dropped = length(dropped), dropped = paste(dropped, collapse = "; "), states_without_own_markers = paste(no_markers, collapse = "; "))
    fd <- file.path(pd, "fit")
    fit <- run_compass_fit(bulk, file.path(pd, "markers_sm.rds"), method_opt, "bulk", scoring, fd, resolution = s)
    fit$fit <- NULL; saveRDS(fit, file.path(fd, "fit.rds"))
    est <- read_props(fd)
    if (s == "tree") { gg <- maj$depth1_majority[match(rownames(est), maj$node)]; stopifnot(!anyNA(gg)); est <- rowsum(est, gg) }
    for (tn in names(truths)) res[[length(res) + 1]] <- score_props(est, truths[[tn]][[d]], paste(s, v)) |>
      mutate(signature = s, version = v, truth = tn)
    cat(s, v, "done\n")
  }
}
info <- bind_rows(info)
prev <- read_csv(file.path(W, "census_run/results/ding_marker_pipeline_scores.csv"), show_col_types = FALSE) |>
  mutate(version = recode(version, `marker pipeline` = "otsu_drop (default)"))
out <- bind_rows(prev, bind_rows(res)) |> arrange(truth, signature, version)
write_csv(info, file.path(W, "census_run/results/ding_marker_variants_info.csv"))
write_csv(out, file.path(W, "census_run/results/ding_marker_variants_scores.csv"))
saveRDS(bind_rows(cosd), file.path(W, "census_run/ding/marker_variants/cosine_long.rds"))
print(as.data.frame(info |> select(-dropped, -states_without_own_markers)))
print(as.data.frame(out |> filter(truth == "all gate-passed, labelled") |> select(signature, version, states_signature, r2_prop, rmse_pp, pct_absent)))
print(as.data.frame(out |> filter(truth != "all gate-passed, labelled") |> select(signature, version, r2_prop, pct_absent)))
