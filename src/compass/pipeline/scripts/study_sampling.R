#!/usr/bin/env Rscript
# study_sampling.R -- sampling arms for one held-out unit
#   Rscript study_sampling.R --params params.json --bundle bundle --unit U --upstream dir --out dir
# Atlas = real cells of every unit outside this one's holdout group (states at params.level). Arms, each
# N cells x seeds:
#   naive            atlas state proportions, uniform within state
#   deconv           the calibration test's rotated proportions for this unit
#   deconv_weighted  same proportions; within-state entropy-balancing weights
#                    matched to the bulk contrast log((bulk_u + 1) / (mean bulk
#                    of the other units + 1)) minus what the new proportions
#                    already explain, on the genes that vary most between unit
#                    bulks and are expressed in the atlas
#   oracle           the unit's true single-cell proportions
# Rule: within a state, n_k <= N_k draws without replacement (weighted keys);
# n_k > N_k takes every cell once, then the rest with replacement by weight.
# Writes metrics.csv (one row per arm x seed), samples/<arm>__<seed>.txt, weights.csv,
# realism.csv (44_realism.R: neighbourhood overlap, realizability, sparsity, pathway
# covariance against half of the unit's real cells; arm real_split = the other half,
# the real-versus-real ceiling) and realism_pathways.csv (one row per gene set).
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "_bootstrap.R"))
lib_source(c("40_study_io.R", "42_study_score.R", "43_sampling.R", "44_realism.R"))

p <- PARAMS; tp <- p$test$params; u <- getarg("--unit"); out <- getarg("--out")
b <- bundle_read(getarg("--bundle")); meta <- b$meta; X <- b$X; lv <- tp$level
lib <- Matrix::colSums(X)
cp10k <- function(genes, cells) t(t(X[genes, cells, drop = FALSE]) / lib[cells]) * 1e4
cal <- readr::read_csv(list.files(getarg("--upstream"), "estimates.csv", recursive = TRUE, full.names = TRUE)[1],
                       show_col_types = FALSE, col_types = readr::cols(unit = "c"))
kind <- tp$bulk_kind %||% names(b$bulk)[1]
bk <- b$bulk[[kind]]; bsamp <- b$bulk_samples[b$bulk_samples$kind == kind, ]
bmean <- sapply(b$units, function(x) rowMeans(bk[, bsamp$sample[bsamp$unit == x], drop = FALSE]))

set.seed(ref_seed_sampling <- sum(utf8ToInt(u)))
atl <- meta[outside_group(meta, u) & !is.na(meta[[lv]]), ]; atlas <- tibble::tibble(cell = atl$cell, state = atl[[lv]])
real_all <- meta$cell[meta$unit == u & !is.na(meta[[lv]])]
real <- if (length(real_all) > tp$max_real_cells) sample(real_all, tp$max_real_cells) else real_all
sub <- if (nrow(atlas) > 20000) sample(atlas$cell, 20000) else atlas$cell
hv <- top_hvgs(X[, sub], tp$hvgs)
pv <- function(x) setNames(as.numeric(x), names(x))
p_atlas <- pv(prop.table(table(atlas$state)))
p_true <- pv(prop.table(table(meta[[lv]][meta$cell %in% real_all])))
cu <- cal[cal$unit == u, ]
p_dec <- setNames(cu$est_rotated, cu$state); p_dec <- p_dec[names(p_dec) %in% atlas$state & p_dec > 0]; p_dec <- p_dec / sum(p_dec)

# bulk contrast and entropy-balancing weights
ug <- unit_groups(meta); others <- colnames(bmean)[ug[colnames(bmean)] != ug[[u]]]
bmean <- bmean[, colnames(bmean) %in% c(u, others), drop = FALSE]; bm_o <- rowMeans(bmean[, others, drop = FALSE])
g0 <- intersect(rownames(bmean), rownames(X)); am <- Matrix::rowMeans(cp10k(g0, sub))
g0 <- g0[am > 0.1 & (bmean[g0, u] + bm_o[g0]) > 1]
gc_ <- names(sort(apply(log1p(bmean[g0, , drop = FALSE]), 1, stats::var), decreasing = TRUE))[seq_len(min(tp$contrast_genes, length(g0)))]
dbulk <- log((bmean[gc_, u] + 1) / (bm_o[gc_] + 1))
Xa <- as.matrix(t(cp10k(gc_, atlas$cell)))
mu_k <- sapply(names(p_dec), function(k) colMeans(Xa[atlas$state == k, , drop = FALSE]))
A <- as.vector(mu_k %*% p_atlas[colnames(mu_k)]); P0 <- as.vector(mu_k %*% p_dec[colnames(mu_k)])
Tg <- P0 * exp(dbulk - log((P0 + 1e-3) / (A + 1e-3)))
cen <- colMeans(Xa); sdv <- apply(Xa, 2, stats::sd); sdv[sdv == 0] <- 1
Z <- sweep(sweep(Xa, 2, cen), 2, sdv, "/"); tz <- (Tg - cen) / sdv
pick <- NULL
for (gm in unlist(tp$gammas)) {
  eb <- entropy_balance(Z, atlas$state, p_dec, tz, gamma = gm)
  eb$gamma <- gm; eb$ess_all <- sum(p_dec[names(eb$ess)] * eb$ess)
  if (eb$ess_all < tp$min_ess && !is.null(pick)) break
  pick <- eb
}
w <- setNames(pick$w, atlas$cell)
readr::write_csv(tibble::tibble(unit = u, gamma = pick$gamma, converged = pick$converged, ess_all = pick$ess_all,
                                fit_r = pick$fit_r, fit_rmse = pick$fit_rmse, target_rmse = pick$target_rmse,
                                n_contrast_genes = length(gc_), bulk_kind = kind), file.path(out, "weights.csv"))

# score every arm x seed against the real cells
lr <- as.matrix(lognorm(X[hv, real])); sr <- meta[[lv]][match(real, meta$cell)]
atlas_mean <- Matrix::rowMeans(lognorm(X[hv, sub]))
bulk_u <- bmean[, u]
arms <- list(naive = list(p = p_atlas, w = NULL), deconv = list(p = p_dec, w = NULL),
             deconv_weighted = list(p = p_dec, w = w), oracle = list(p = p_true, w = NULL))[unlist(tp$arms)]
dir.create(file.path(out, "samples"), showWarnings = FALSE)
rows <- list()
rz <- tp$realism; gsets <- read_gene_sets(rz$gene_sets)
halves <- split_real(real, seed = sum(utf8ToInt(u)))
g_rz <- rownames(X)[Matrix::rowSums(X[, real, drop = FALSE] != 0) > 0]   # genes expressed in the unit
R_rz <- X[g_rz, halves$ref]; hv_rz <- top_hvgs(R_rz, rz$hvgs)
rz_rows <- list(); pw_rows <- list(); nn_rows <- list(); n_rz <- min(length(halves$ceiling), tp$n_cells)
wi <- isTRUE(rz$pathway_within)   # pathway covariance within each state (multi-cell-type tissue)
R_st <- if (wi) meta[[lv]][match(halves$ref, meta$cell)] else NULL
score_rz <- function(cells, arm, seed) {
  cs <- realism_subset(cells, n_rz, seed)
  r <- realism_metrics(X[g_rz, cs], R_rz, hv_rz, gsets, unlist(rz$ks), rz$npc, rz$quantile,
                       S_states = if (wi) meta[[lv]][match(cs, meta$cell)] else NULL, R_states = R_st)
  rz_rows[[length(rz_rows) + 1]] <<- dplyr::mutate(r$summary, unit = u, level = lv, arm = arm, seed = seed)
  if (nrow(r$pathways)) pw_rows[[length(pw_rows) + 1]] <<- dplyr::mutate(r$pathways, unit = u, arm = arm, seed = seed)
  nn_rows[[length(nn_rows) + 1]] <<- tibble::tibble(unit = u, arm = arm, seed = seed, ratio = signif(r$nn_ratio, 4))
}
for (a in names(arms)) for (s in seq_len(tp$seeds)) {
  set.seed(1000 * s + sum(utf8ToInt(u)))
  cells <- sample_atlas(atlas, arms[[a]]$p, tp$n_cells, arms[[a]]$w)
  writeLines(cells, file.path(out, "samples", paste0(a, "__", s, ".txt")))
  ls <- as.matrix(lognorm(X[hv, cells])); ss <- meta[[lv]][match(cells, meta$cell)]
  pb <- Matrix::rowSums(X[intersect(rownames(X), names(bulk_u)), cells])
  rows[[length(rows) + 1]] <- dplyr::mutate(cell_metrics(ls, ss, lr, sr, atlas_mean, pb, bulk_u),
                                            unit = u, level = lv, arm = a, seed = s, n_unique = length(unique(cells)))
  score_rz(cells, a, s)
}
score_rz(halves$ceiling, "real_split", 1L)   # cut to n_rz inside, like every arm
readr::write_csv(dplyr::bind_rows(rz_rows), file.path(out, "realism.csv"))
readr::write_csv(dplyr::bind_rows(pw_rows), file.path(out, "realism_pathways.csv"))
readr::write_csv(dplyr::bind_rows(nn_rows), file.path(out, "realism_nn.csv.gz"))   # per-cell distance / tau
readr::write_csv(dplyr::bind_rows(rows), file.path(out, "metrics.csv"))
say("sampling: unit ", u, " gamma ", pick$gamma, " ESS ", round(pick$ess_all, 2), " fit r ", round(pick$fit_r, 2))
