#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# run_benchmark.R -- staged driver
#
# Three stages, so Slurm can run the methods in parallel without any of them
# repeating the expensive shared setup:
#
#   --stage prepare   merge the two simulation files (bulk + truth) and the two
#                     Seurat atlases; write caches. Run once.
#   --stage method    run ONE method and write results/fits/<method>__<res>.rds.
#                     Skips immediately if that file exists, unless --force.
#   --stage collect   read every fit on disk, score, write tables and figures.
#   --stage all       prepare -> every enabled method -> collect  (the default;
#                     what you want interactively, not on the cluster)
#
# Examples
#   Rscript run_benchmark.R --stage prepare
#   Rscript run_benchmark.R --stage method --methods BayesPrism
#   Rscript run_benchmark.R --stage collect
#   Rscript run_benchmark.R --methods MuSiC,COMPASS --force
#   Rscript run_benchmark.R --list-methods          # print enabled methods, exit
#   Rscript run_benchmark.R --export-cibersortx
#
# Outputs (project$out_dir):
#   fits/<method>__<resolution>.rds   one per method, the caching unit
#   metrics_pooled.csv                R^2 / RMSE per method    <- the table
#   metrics_per_sample.csv  metrics_per_state.csv
#   proportions_long.csv              estimate vs truth, tidy
#   compass_se.csv                    cellGeometry SEs per state
#   coverage_overall.csv  coverage_by_state.csv  coverage_cells.csv
#   fig_metrics_bars.png              <- the bar graph
#   fig_compass_se.png  fig_scatter.png
# ---------------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
getarg <- function(flag, default = NULL) {
  i <- which(args == flag)
  if (!length(i)) return(default)
  if (i[1] == length(args) || startsWith(args[i[1] + 1], "--")) return(TRUE)
  args[i[1] + 1]
}
csv <- function(x) if (is.null(x) || isTRUE(x)) NULL else strsplit(x, ",")[[1]]

here <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) getwd())
for (f in sort(list.files(file.path(here, "R"), pattern = "\\.R$", full.names = TRUE))) source(f)

cfg   <- load_config(getarg("--config", file.path(here, "config.yml")))
stage <- getarg("--stage", "all")
force <- isTRUE(getarg("--force"))
say("config: ", cfg$project$name, " | stage: ", stage)

methods     <- enabled_methods(cfg)
# let submit_all.sh ask R which methods are on, rather than grepping config.yml
if (isTRUE(getarg("--list-methods"))) { cat(paste(methods, collapse = "\n"), "\n", sep = ""); quit(save = "no") }
resolutions <- names(cfg$resolutions)
if (!is.null(csv(getarg("--methods"))))     methods     <- intersect(methods, csv(getarg("--methods")))
if (!is.null(csv(getarg("--resolutions")))) resolutions <- intersect(resolutions, csv(getarg("--resolutions")))

FITDIR <- file.path(cfg$project$out_dir, "fits")
dir.create(FITDIR, showWarnings = FALSE, recursive = TRUE)
fitfile <- function(m, r) file.path(FITDIR, sprintf("%s__%s.rds", m, r))

RUNNERS <- list(MuSiC = run_music, Bisque = run_bisque, BayesPrism = run_bayesprism,
                CIBERSORTx = run_cibersortx, COMPASS = run_compass)

# ===========================================================================
# shared inputs
# ===========================================================================
sim <- NULL; bulk_counts <- NULL; truth <- NULL
.load_shared <- function() {
  sim         <<- load_simulation(cfg, force = force)
  bulk_counts <<- merge_sim_bulk(sim, how = cfg$simulation$merge %||% "sum")
  truth       <<- if (identical(cfg$single_cell$mode, "simulation")) {
                    merge_sim_truth(sim)
                  } else {
                    single_cell_truth(cfg, resolutions[1])
                  }
  invisible(NULL)
}

# Marker union, used to subset the atlas genes (atlas$gene_subset mode="markers")
.marker_union <- function(sim) {
  g <- unique(unlist(lapply(sim, function(x)
    c(unlist(x$mk$geneset), rownames(x$mk$genemeans_filtered)))))
  say("markers: ", length(g), " genes across compartments")
  g
}

# ===========================================================================
if (stage %in% c("prepare", "all")) {
  say("================  stage: prepare  ================")
  .load_shared()
  # COMPASS with markers_source='simulation' needs no Seurat atlas at all
  needs_atlas <- any(methods %in% c("MuSiC", "Bisque", "BayesPrism", "CIBERSORTx")) ||
                 identical(cfg$methods$COMPASS$markers_source, "seurat")
  libs <- NULL
  if (needs_atlas) {
    atlas <- prepare_tcm_atlas(cfg, force = force)
    libs  <- atlas_slice(atlas, cfg, resolutions[1],
                         keep_genes = .marker_union(sim))$lib_per_state
  } else say("prepare: no method needs the Seurat atlas -- skipping the merge")

  saveRDS(list(bulk = bulk_counts, truth = truth, lib_per_state = libs),
          file.path(cfg$project$cache_dir, "bulk_truth.rds"))
  say("prepare: cached bulk + truth", if (is.null(libs)) "" else " + per-state library sizes")
  if (stage == "prepare") { say("prepare done"); quit(save = "no") }
}

# ===========================================================================
if (stage %in% c("method", "all")) {
  if (is.null(bulk_counts)) {
    bt <- file.path(cfg$project$cache_dir, "bulk_truth.rds")
    if (!file.exists(bt)) stop("run --stage prepare first (no ", bt, ")")
    x <- readRDS(bt); bulk_counts <- x$bulk; truth <- x$truth
    say("method: loaded cached bulk ", nrow(bulk_counts), " x ", ncol(bulk_counts))
  }

  needs_atlas <- any(methods %in% c("MuSiC", "Bisque", "BayesPrism", "CIBERSORTx")) ||
                 identical(cfg$methods$COMPASS$markers_source, "seurat")
  atlas <- if (needs_atlas) prepare_tcm_atlas(cfg, force = FALSE) else NULL
  if (identical(cfg$methods$COMPASS$markers_source, "simulation") && is.null(sim))
    sim <- load_simulation(cfg)

  for (res in resolutions) {
    say("================  resolution: ", res, "  ================")
    sl <- if (!is.null(atlas))
      atlas_slice(atlas, cfg, res, keep_genes = .marker_union(sim %||% load_simulation(cfg)))
      else list(counts = NULL, meta = NULL, states = rownames(truth), samples = NULL)

    if ((isTRUE(getarg("--export-cibersortx")) || "CIBERSORTx" %in% methods) &&
        !is.null(sl$counts)) {
      # CIBERSORTx gets its own slice: a smaller cell cap, because the reference
      # is one column per cell and the web app has upload limits, and the full
      # shared gene space, because selecting its own signature genes is part of
      # the method. See the header of R/13_cibersortx.R.
      cx   <- cfg$methods$CIBERSORTx
      cfgx <- cfg
      if (!is.null(cx$max_cells_per_state))
        cfgx$atlas$max_cells_per_state <- cx$max_cells_per_state
      if (!identical(cx$use_full_genes, FALSE))
        cfgx$atlas$gene_subset <- list(mode = "none")
      slx <- if (identical(cfgx$atlas, cfg$atlas)) sl else
               atlas_slice(atlas, cfgx, res, keep_genes = NULL)
      export_cibersortx_inputs(bulk_counts, slx, cfgx, res)
      rm(slx); gc(verbose = FALSE)
    }
    if (isTRUE(getarg("--export-cibersortx"))) next

    for (m in methods) {
      ff <- fitfile(m, res)
      if (file.exists(ff) && !force) { say("skip ", m, "[", res, "] -- ", basename(ff), " exists (--force to redo)"); next }
      say("---- ", m, " / ", res)
      fit <- tryCatch(
        if (m == "COMPASS") RUNNERS[[m]](bulk_counts, sl, cfg, res, sim = sim)
        else                RUNNERS[[m]](bulk_counts, sl, cfg, res),
        error = function(e) { say("!! ", m, " failed: ", conditionMessage(e)); NULL })
      if (is.null(fit)) next
      saveRDS(fit, ff)
      say(sprintf("%s[%s] done in %.1f min -> %s", m, res, fit$runtime / 60, basename(ff)))
    }
  }
  if (stage == "method") { say("method stage done"); quit(save = "no") }
}

# ===========================================================================
if (stage %in% c("collect", "all")) {
  say("================  stage: collect  ================")
  if (is.null(truth)) {
    bt <- file.path(cfg$project$cache_dir, "bulk_truth.rds")
    if (!file.exists(bt)) stop("run --stage prepare first")
    truth <- readRDS(bt)$truth
  }
  fits <- list.files(FITDIR, pattern = "\\.rds$", full.names = TRUE)
  if (!length(fits)) stop("no fits in ", FITDIR, " -- run --stage method first")
  say("collect: ", length(fits), " fit(s)")

  sc_scale <- cfg$scoring$scale %||% 100
  pooled <- list(); persamp <- list(); perstate <- list(); longp <- list()
  setbl  <- list(); cov_all <- list(); cov_state <- list(); cov_cells <- list()

  # per-state mean library size, needed to put mRNA fractions on the cell scale
  libs <- readRDS(file.path(cfg$project$cache_dir, "bulk_truth.rds"))$lib_per_state

  .to_cell <- function(p, m) {
    kind <- cfg$methods[[m]]$abundance_kind %||% "cell"
    if (identical(kind, "mrna") && isTRUE(cfg$scoring$convert_mrna_to_cell))
      mrna_to_cell_fraction(p, libs) else p
  }

  for (f in fits) {
    fit <- readRDS(f); m <- fit$method; res <- fit$resolution
    fit$props <- .to_cell(fit$props, m)
    s <- score_proportions(fit$props, truth, scale = sc_scale)
    tag <- function(d) dplyr::mutate(d, method = m, resolution = res)
    # CI on the score, only for methods that report an SE (COMPASS)
    mci <- if (!is.null(fit$se))
      metric_ci_from_se(fit$props, fit$se, truth, rdf = fit$rdf %||% Inf,
                        level = cfg$scoring$coverage_level %||% 0.95,
                        n_draws = cfg$scoring$metric_ci_draws %||% 2000L,
                        scale = sc_scale, seed = cfg$project$seed %||% 43L)
    else NULL
    # pooled over all states ("All") plus a row per lineage
    pl <- score_by_lineage(fit$props, truth, compartments = names(cfg$simulation$files),
                           scale = sc_scale)
    if (!is.null(mci))
      pl <- dplyr::bind_rows(
        dplyr::bind_cols(dplyr::filter(pl, .data$lineage == "All"), mci),
        dplyr::filter(pl, .data$lineage != "All"))
    pooled[[length(pooled)+1]] <- tag(pl)
    persamp[[length(persamp)+1]]   <- tag(s$per_sample)
    perstate[[length(perstate)+1]] <- tag(s$per_state)
    longp[[length(longp)+1]]       <- tag(tidy_proportions(fit$props, truth, sc_scale))
    say(sprintf("  %-11s[%s] R2=%+.3f  RMSE=%.2f pp%s", m, res, s$pooled$r2, s$pooled$rmse,
                if (is.null(mci)) "" else
                  sprintf("   R2 CI [%+.3f, %+.3f]", mci$r2_lo, mci$r2_hi)))

    # extras from the methods that also ran NNLS
    if (!is.null(fit$extra)) for (nm in names(fit$extra)) {
      fit$extra[[nm]] <- .to_cell(fit$extra[[nm]], m)
      s2 <- score_proportions(fit$extra[[nm]], truth, scale = sc_scale)
      pooled[[length(pooled)+1]]   <- dplyr::mutate(s2$pooled, method = nm, resolution = res)
      longp[[length(longp)+1]]     <- dplyr::mutate(
        tidy_proportions(fit$extra[[nm]], truth, sc_scale), method = nm, resolution = res)
    }

    # ---- cellGeometry standard errors + coverage (COMPASS only) ----------
    if (!is.null(fit$se)) {
      k <- intersect(rownames(fit$se), rownames(truth))
      setbl[[length(setbl)+1]] <- tibble::tibble(
        state      = k,
        mean_est   = rowMeans(fit$props[k, , drop = FALSE]) * sc_scale,
        mean_se    = rowMeans(fit$se[k, , drop = FALSE],    na.rm = TRUE) * sc_scale,
        # the confint() bounds -- the same interval the coverage table audits
        mean_lower = if (is.null(fit$lower)) NA_real_ else
                       rowMeans(fit$lower[k, , drop = FALSE], na.rm = TRUE) * sc_scale,
        mean_upper = if (is.null(fit$upper)) NA_real_ else
                       rowMeans(fit$upper[k, , drop = FALSE], na.rm = TRUE) * sc_scale,
        mean_truth = rowMeans(truth[k, , drop = FALSE])     * sc_scale,
        se_type    = fit$se_type %||% NA_character_,
        method = m, resolution = res)
      cv <- if (!is.null(fit$lower))
        coverage_from_ci(fit$lower, fit$upper, truth,
                         level = cfg$scoring$coverage_level %||% 0.95, scale = sc_scale)
      else
        coverage_from_se(fit$props, fit$se, truth,
                         level = cfg$scoring$coverage_level %||% 0.95,
                         scale = sc_scale, rdf = fit$rdf %||% Inf)
      say(sprintf("  %-11s[%s] coverage=%.1f%% at mean width %.2f pp",
                  m, res, 100 * cv$overall$coverage, cv$overall$mean_width))
      cov_all[[length(cov_all)+1]]     <- tag(cv$overall)
      cov_state[[length(cov_state)+1]] <- tag(cv$by_state)
      cov_cells[[length(cov_cells)+1]] <- tag(cv$cells)
    }
  }

  O  <- cfg$project$out_dir
  wr <- function(x, f) if (length(x)) { d <- dplyr::bind_rows(x)
    readr::write_csv(d, file.path(O, f)); say("wrote ", f, " (", nrow(d), " rows)"); d } else NULL

  pooled_tbl <- wr(pooled,  "metrics_pooled.csv")
  wr(persamp,  "metrics_per_sample.csv")
  wr(perstate, "metrics_per_state.csv")
  long_tbl   <- wr(longp,   "proportions_long.csv")
  se_tbl     <- wr(setbl,   "compass_se.csv")
  wr(cov_all,   "coverage_overall.csv")
  cov_state_tbl <- wr(cov_state, "coverage_by_state.csv")
  wr(cov_cells, "coverage_cells.csv")

  if (!is.null(pooled_tbl)) {
    plot_metrics_bars(pooled_tbl, level = cfg$scoring$coverage_level %||% 0.95,
                      split_by_lineage = FALSE,
                      ci_style = cfg$scoring$ci_style %||% "none",
                      file = file.path(O, "fig_metrics_bars.png"))
    if (isTRUE(cfg$scoring$split_by_lineage))
      plot_metrics_bars(pooled_tbl, level = cfg$scoring$coverage_level %||% 0.95,
                        split_by_lineage = TRUE,
                        ci_style = cfg$scoring$ci_style %||% "none",
                        file = file.path(O, "fig_metrics_bars_by_lineage.png"))
  }
  if (!is.null(se_tbl))     plot_compass_se(se_tbl, bars = cfg$scoring$se_bars %||% "ci",
                                            level = cfg$scoring$coverage_level %||% 0.95,
                                            file = file.path(O, "fig_compass_se.png"))
  if (!is.null(long_tbl))   plot_scatter(long_tbl,        file = file.path(O, "fig_scatter.png"))
  say("done -> ", O)
}
