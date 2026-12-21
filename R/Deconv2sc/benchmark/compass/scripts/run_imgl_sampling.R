# iMGL single-cell sampling, leave-one-condition-out. Atlas = real cells of the
# other 9 conditions (depth-1 states). Arms (N = 2,000 cells, 5 seeds):
#   naive     atlas state proportions, uniform within state
#   deconv    rotated-calibrated cellGeometry depth-1 proportions (raw signature,
#             held-out reference; factor_k = mean truth / mean estimate over the
#             9 atlas conditions), uniform within state
#   deconv_w  same proportions, entropy-balancing weights matched to the bulk
#             contrast: log((TPM_u+1)/(mean TPM_atlas+1)) minus the part the new
#             proportions already explain, on 300 genes that vary most between
#             condition-mean bulks and are expressed in the atlas
#   oracle    held-out condition's true single-cell proportions, uniform
# Scored against the held-out condition's real cells (<= 3,000): composition
# TVD, state-mean r, covariance error (500 atlas HVGs), bulk Pearson, LFC r
# (sample vs atlas, against real vs atlas, 500 HVGs), and classifier AUC (real vs
# sampled, logistic regression on 20 PCs, 5-fold CV). Cell IDs of every sample
# saved, so scores can be recomputed. Usage (R): W <- "<work folder>"; source(...)
suppressPackageStartupMessages({ library(Seurat); library(tidyverse); library(Matrix) })
source(file.path(W, "repos/Deconv2sc/R/Deconv2sc/benchmark/compass/scripts/sample_atlas.R"))
N_CELLS <- 2000; SEEDS <- 1:5; N_CON <- 300; N_HV <- 500; GAMMAS <- c(100, 10, 1); MIN_ESS <- 0.2
OUT <- file.path(W, "census_run/thesis/imgl_sampling"); dir.create(file.path(OUT, "samples"), recursive = TRUE, showWarnings = FALSE)
so <- readRDS(file.path(W, "data/imgl/imgl_seurat.rds")); so <- DietSeurat(so, layers = "counts", assays = "RNA")
X <- LayerData(so, layer = "counts"); md <- so@meta.data; rm(so); invisible(gc())
lib <- Matrix::colSums(X)
bulk <- as.matrix(read.delim(file.path(W, "data/imgl/imgl_bulk_tpm.tsv"), row.names = 1, check.names = FALSE))
bunit <- sub("_rep[0-9]+$", "", colnames(bulk)); CONDS <- sort(unique(md$condition))
bmean <- sapply(CONDS, function(u) rowMeans(bulk[, bunit == u, drop = FALSE]))
truth <- md |> count(unit = condition, state = depth1) |> group_by(unit) |> mutate(prop = n / sum(n)) |> ungroup()
est <- read_csv(file.path(W, "census_run/thesis/imgl/estimates.csv"), show_col_types = FALSE) |> filter(variant == "raw", depth == "depth1") |>
  group_by(unit, state) |> summarise(est = mean(est), .groups = "drop")
cp10k <- function(genes, cells) t(t(X[genes, cells, drop = FALSE]) / lib[cells]) * 1e4
lognorm <- function(genes, cells) log1p(cp10k(genes, cells))
pvec <- function(df, col) setNames(df[[col]], df$state)
tvd <- function(a, b) { s <- union(names(a), names(b)); a <- a[s]; b <- b[s]; a[is.na(a)] <- 0; b[is.na(b)] <- 0; 0.5 * sum(abs(a / sum(a) - b / sum(b))) }
cv_auc <- function(A, B) {   # A, B: cells x features
  Y <- c(rep(1, nrow(A)), rep(0, nrow(B))); M <- rbind(A, B); M <- scale(M); M[is.na(M)] <- 0
  pcs <- prcomp(M, rank. = 20)$x; fold <- sample(rep(1:5, length.out = length(Y))); sc <- numeric(length(Y))
  for (f in 1:5) { tr <- fold != f; d <- data.frame(y = Y, pcs)
    m <- suppressWarnings(glm(y ~ ., data = d[tr, ], family = binomial)); sc[!tr] <- predict(m, d[!tr, ], type = "response") }
  r <- rank(sc); (sum(r[Y == 1]) - sum(Y) * (sum(Y) + 1) / 2) / (sum(Y) * sum(Y == 0))
}
res <- list(); diag <- list()
for (u in CONDS) {
  set.seed(match(u, CONDS))
  atl_cells <- rownames(md)[md$condition != u]; real_all <- rownames(md)[md$condition == u]
  real <- if (length(real_all) > 3000) sample(real_all, 3000) else real_all
  atlas <- tibble(cell = atl_cells, state = md[atl_cells, "depth1"])
  # HVGs from atlas only
  sub <- sample(atl_cells, min(20000, length(atl_cells))); ln <- lognorm(rownames(X), sub); mu <- Matrix::rowMeans(ln); v <- Matrix::rowMeans(ln^2) - mu^2
  hv <- names(sort(v[mu > 0.1], decreasing = TRUE))[seq_len(N_HV)]; rm(ln); invisible(gc())
  # proportions
  p_atlas <- prop.table(table(atlas$state)); p_atlas <- setNames(as.numeric(p_atlas), names(p_atlas))
  p_true <- pvec(filter(truth, unit == u), "prop")
  tr9 <- truth |> filter(unit != u) |> select(unit, state, prop) |> full_join(est |> filter(unit != u), by = c("unit", "state")) |>
    mutate(across(c(prop, est), ~ replace_na(.x, 0))) |> group_by(state) |> summarise(f = mean(prop) / max(mean(est), 1e-6))
  e_u <- est |> filter(unit == u) |> left_join(tr9, by = "state") |> mutate(p = est * replace_na(f, 1)) ; p_dec <- pvec(e_u, "p"); p_dec <- p_dec / sum(p_dec)
  # bulk contrast on constraint genes
  others <- setdiff(CONDS, u); bm_o <- rowMeans(bmean[, others])
  g0 <- intersect(rownames(bmean), rownames(X)); amean <- Matrix::rowMeans(cp10k(g0, sub)); g0 <- g0[amean > 0.1 & (bmean[g0, u] + bm_o[g0]) > 1]
  bv <- apply(log1p(bmean[g0, ]), 1, var); gc_ <- names(sort(bv, decreasing = TRUE))[seq_len(N_CON)]
  dbulk <- log((bmean[gc_, u] + 1) / (bm_o[gc_] + 1))
  Xa <- as.matrix(t(cp10k(gc_, atl_cells)))                         # atlas cells x constraint genes (CP10k)
  mu_k <- sapply(names(p_dec), function(k) colMeans(Xa[atlas$state == k, , drop = FALSE]))   # genes x states
  A <- as.vector(mu_k %*% p_atlas[colnames(mu_k)]); P0 <- as.vector(mu_k %*% p_dec[colnames(mu_k)])
  Tg <- P0 * exp(dbulk - log((P0 + 1e-3) / (A + 1e-3)))
  cen <- colMeans(Xa); sdv <- apply(Xa, 2, sd); sdv[sdv == 0] <- 1
  Z <- sweep(sweep(Xa, 2, cen), 2, sdv, "/"); tz <- (Tg - cen) / sdv
  pick <- NULL
  for (gm in GAMMAS) { eb <- entropy_balance(Z, atlas$state, p_dec, tz, gamma = gm)
    ess_all <- sum(p_dec[names(eb$ess)] * eb$ess); pick <- eb; pick$gamma <- gm; pick$ess_all <- ess_all; if (ess_all < MIN_ESS) break }
  if (pick$ess_all < MIN_ESS && length(GAMMAS) > 1) { gm <- GAMMAS[max(1, match(pick$gamma, GAMMAS) - 1)]; pick <- entropy_balance(Z, atlas$state, p_dec, tz, gamma = gm); pick$gamma <- gm; pick$ess_all <- sum(p_dec[names(pick$ess)] * pick$ess) }
  w <- setNames(pick$w, atl_cells)
  diag[[u]] <- tibble(unit = u, gamma = pick$gamma, converged = pick$converged, ess_all = pick$ess_all, fit_r = pick$fit_r,
                      fit_rmse = pick$fit_rmse, target_rmse = pick$target_rmse, tvd_dec_true = tvd(p_dec, p_true), tvd_atlas_true = tvd(p_atlas, p_true))
  # real-cell references for scoring
  lr <- as.matrix(lognorm(hv, real)); la_mean <- Matrix::rowMeans(lognorm(hv, sub)); real_lfc <- rowMeans(lr) - la_mean
  sr <- md[real, "depth1"]; bk <- log1p(bmean[intersect(rownames(bmean), rownames(X)), u])
  arms <- list(naive = list(p = p_atlas, w = NULL), deconv = list(p = p_dec, w = NULL), deconv_w = list(p = p_dec, w = w), oracle = list(p = p_true, w = NULL))
  for (a in names(arms)) for (s in SEEDS) {
    set.seed(1000 * match(u, CONDS) + s); cells <- sample_atlas(atlas, arms[[a]]$p, N_CELLS, arms[[a]]$w)
    write_lines(cells, file.path(OUT, "samples", paste0(u, "__", a, "__", s, ".txt")))
    ls <- as.matrix(lognorm(hv, cells)); ss <- md[cells, "depth1"]
    common <- intersect(unique(ss), unique(sr)); wt <- table(sr)[common]
    st_r <- weighted.mean(sapply(common, function(k) suppressWarnings(cor(rowMeans(ls[, ss == k, drop = FALSE]), rowMeans(lr[, sr == k, drop = FALSE])))), wt, na.rm = TRUE)
    cr <- cov(t(lr)); cs <- cov(t(ls))
    pb <- Matrix::rowSums(X[names(bk), cells]); pb <- log1p(pb / sum(pb) * 1e6); keep <- pb > 0 | bk > 0
    res[[length(res) + 1]] <- tibble(unit = u, arm = a, seed = s, comp_tvd = tvd(prop.table(table(ss)), prop.table(table(sr))),
      state_mean_r = st_r, cov_rel_err = norm(cs - cr, "F") / norm(cr, "F"), bulk_pearson = cor(pb[keep], bk[keep]),
      lfc_r = cor(rowMeans(ls) - la_mean, real_lfc), auc = cv_auc(t(lr), t(ls)), n_unique = length(unique(cells)))
  }
  cat(format(Sys.time(), "%H:%M"), u, "gamma", pick$gamma, "ESS", round(pick$ess_all, 2), "fit_r", round(pick$fit_r, 2), "\n")
}
scores <- bind_rows(res); write_csv(scores, file.path(W, "census_run/results/imgl_sampling_scores.csv")); write_csv(bind_rows(diag), file.path(OUT, "weighting_diagnostics.csv"))
print(as.data.frame(scores |> group_by(arm) |> summarise(across(comp_tvd:n_unique, ~ round(median(.x), 3)))))
print(as.data.frame(bind_rows(diag) |> mutate(across(where(is.numeric), ~ round(.x, 3)))))
