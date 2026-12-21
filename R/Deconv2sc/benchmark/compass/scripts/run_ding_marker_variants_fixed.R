# Same comparison as run_ding_marker_variants.R, but with deconvolve()'s bulk
# sync patched IN THIS SESSION ONLY: R/deconv.R calls
#   cellGeometry::updateMarkers(object = cell.markers, bulkdata = bulk.data)
# which reselects marker genes from scratch and so discards any gene set chosen
# by marker_pipeline()/apply_marker_set(). The patch keeps the signature's own
# gene set, minus genes absent from the bulk. Raw signatures go through the
# same patched sync, so every row here is comparable (raw rows differ slightly
# from the earlier, unpatched raw fits).
suppressPackageStartupMessages(library(tidyverse))
REPO <- file.path(W, "repos/Deconv2sc"); B <- file.path(REPO, "R/Deconv2sc/benchmark/compass"); DR <- file.path(REPO, "R/Deconv2sc")
source(file.path(B, "scripts/census_benchmark.R")); source_pipeline(REPO)
source(file.path(DR, "R/markers.R")); source(file.path(B, "scripts/score_tree_vs_raw.R"))
sync_markers_keep <- function(mk, bulk) {
  keep <- intersect(unique(unlist(mk$geneset)), rownames(bulk))
  u <- cellGeometry::updateMarkers(mk, add_gene = keep, remove_gene = setdiff(rownames(mk$genemeans), keep), verbose = FALSE)
  stopifnot(setequal(unique(unlist(u$geneset)), keep))
  u
}
dtxt <- paste(deparse(deconvolve), collapse = "\n")
pat <- "cellGeometry::updateMarkers\\(object = cell\\.markers,\\s*bulkdata = bulk\\.data\\)"
stopifnot(grepl(pat, dtxt)); dtxt <- sub(pat, "sync_markers_keep(cell.markers, bulk.data)", dtxt)
deconvolve <- eval(parse(text = dtxt)); environment(deconvolve) <- globalenv()
method_opt <- yaml::read_yaml(file.path(B, "methods/compass.yml")); stopifnot(method_opt$deconvolve$convert_bulk == "qqmap")
scoring <- yaml::read_yaml(file.path(B, "steps/scoring.yml"))
OUT <- file.path(W, "census_run/ding"); D <- file.path(W, "data/ding_pbmc")
bulk <- read.delim(file.path(D, "ding_pbmc_bulk_tpm.tsv"), check.names = FALSE)
g <- sub("^ENSG[0-9.]+_", "", bulk$gene); bulk <- as.matrix(bulk[, c("PBMC1", "PBMC2")]); bulk <- rowsum(bulk, g)
truths <- list(`conf >= 0.5 (kept)` = readRDS(file.path(OUT, "truth.rds")),
               `all gate-passed, labelled` = readRDS(file.path(OUT, "truth_all_gated.rds")))
maj <- read_csv(file.path(OUT, "tree", "node_depth1_majority.csv"), show_col_types = FALSE)
sigs <- list(depth1 = file.path(OUT, "fit/depth1"), depth2 = file.path(OUT, "fit/depth2"), tree = file.path(OUT, "tree/fit"))
variants <- list(raw = NULL, otsu_drop = list(thr = "otsu", drop = TRUE), otsu_keep = list(thr = "otsu", drop = FALSE),
                 `t0.8_drop` = list(thr = 0.8, drop = TRUE), `t0.8_keep` = list(thr = 0.8, drop = FALSE))
res <- list(); info <- list(); cosd <- list()
for (s in names(sigs)) {
  mk <- readRDS(file.path(sigs[[s]], "markers_raw.rds")); d <- if (s == "depth2") "depth2" else "depth1"
  for (v in names(variants)) {
    if (is.null(variants[[v]])) { mk2 <- mk; dropped <- character(); thr <- NA_real_ }
    else {
      tr <- trim_coexp(mk, threshold = variants[[v]]$thr); thr <- attr(tr, "threshold")
      if (variants[[v]]$drop) { dd <- drop_low_expr(mk, tr); mk2 <- apply_marker_set(dd$mk, dd$markers); dropped <- dd$dropped }
      else { mk2 <- apply_marker_set(mk, tr); dropped <- character() }
    }
    pd <- file.path(OUT, "marker_variants_fixed", s, v); dir.create(pd, showWarnings = FALSE, recursive = TRUE)
    saveRDS(mk2, file.path(pd, "markers_sm.rds"))
    synced <- sync_markers_keep(mk2, bulk); cs <- cellGeometry::cos_similarity(synced); od <- cs[upper.tri(cs)]
    cosd[[length(cosd) + 1]] <- tibble(signature = s, variant = v, cosine = od)
    info[[length(info) + 1]] <- tibble(signature = s, variant = v, coexp_threshold = thr, states = ncol(synced$genemeans),
      genes_used = length(unique(unlist(synced$geneset))), median_cos = median(od, na.rm = TRUE), pairs_above_0.9 = sum(od > 0.9, na.rm = TRUE),
      n_dropped = length(dropped), dropped = paste(dropped, collapse = "; "))
    fd <- file.path(pd, "fit")
    ok <- tryCatch({
      fit <- run_compass_fit(bulk, file.path(pd, "markers_sm.rds"), method_opt, "bulk", scoring, fd, resolution = s)
      fit$fit <- NULL; saveRDS(fit, file.path(fd, "fit.rds")); TRUE
    }, error = function(e) { cat(s, v, "FIT FAILED:", conditionMessage(e), "\n"); FALSE })
    if (!ok) { res[[length(res) + 1]] <- tibble(fit = paste(s, v), signature = s, version = v, truth = names(truths), note = "fit failed"); next }
    est <- read_props(fd)
    if (s == "tree") { gg <- maj$depth1_majority[match(rownames(est), maj$node)]; stopifnot(!anyNA(gg)); est <- rowsum(est, gg) }
    for (tn in names(truths)) res[[length(res) + 1]] <- score_props(est, truths[[tn]][[d]], paste(s, v)) |> mutate(signature = s, version = v, truth = tn)
    cat(s, v, "done\n")
  }
}
info <- bind_rows(info); out <- bind_rows(res)
write_csv(info, file.path(W, "census_run/results/ding_marker_variants_fixed_info.csv"))
write_csv(out, file.path(W, "census_run/results/ding_marker_variants_fixed_scores.csv"))
saveRDS(bind_rows(cosd), file.path(OUT, "marker_variants_fixed", "cosine_long.rds"))
print(as.data.frame(info |> select(-dropped)))
print(as.data.frame(out |> select(truth, signature, version, states_signature, r2_prop, rmse_pp, pct_absent)))
