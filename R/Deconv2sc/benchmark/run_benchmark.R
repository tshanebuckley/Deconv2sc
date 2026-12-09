#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# run_benchmark.R -- staged driver
#
#   --stage prepare   merge the two simulation files (bulk + truth) and, if any
#                     enabled method needs it, the two Seurat atlases; cache.
#   --stage method    run the selected methods; each writes
#                     <out_dir>/fits/<method>__<res>.rds and is skipped next
#                     time if that file exists (unless --force).
#   --stage collect   score every fit on disk; write tables and figures.
#   --stage all       prepare -> methods -> collect, in this process (default).
#   --stage cibersortx  write the CIBERSORTx web-app input files, on their own
#                     (independent of the other stages); add --slurm to run it
#                     as a Slurm job instead. Results are imported by collect
#                     from methods$CIBERSORTx$results_files.
#   --stage submit    the same three stages as Slurm jobs: writes one sbatch
#                     script per job under <out_dir>/slurm/ with every path
#                     written out in full, and submits them chained with
#                     --dependency. --dry-run writes the scripts only.
#
# Options
#   --config FILE        default: config.yml beside this script. Relative
#                        paths INSIDE the config are relative to the config
#                        file's own directory, wherever you run this from.
#   --methods A,B        narrow the methods enabled in the config
#   --resolutions r1,r2  narrow the resolutions
#   --force              ignore cached fits / caches
#   --list-methods       print the enabled methods and exit
#
# Nothing here reads environment variables: everything comes from the config
# file and these arguments.
#
# Examples
#   Rscript /ix/.../benchmark/run_benchmark.R --config /ix/.../my_config.yml
#   Rscript run_benchmark.R --stage method --methods MuSiC
#   Rscript run_benchmark.R --stage submit --dry-run
#
# Outputs (project$out_dir):
#   fits/<method>__<resolution>.rds   one per method, the caching unit
#   metrics_pooled.csv                R^2 / RMSE per method    <- the table
#   metrics_per_sample.csv  metrics_per_state.csv
#   proportions_long.csv              estimate vs truth, tidy
#   compass_se.csv                    cellGeometry SEs per state
#   coverage_overall.csv  coverage_by_state.csv  coverage_cells.csv
#   fig_metrics_bars.png  fig_metrics_bars_by_lineage.png
#   fig_metrics_by_state.png  fig_compass_se.png  fig_scatter.png
# ---------------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
getarg <- function(flag, default = NULL) {
  i <- which(args == flag)
  if (!length(i)) return(default)
  if (i[1] == length(args) || startsWith(args[i[1] + 1], "--")) return(TRUE)
  args[i[1] + 1]
}
csv <- function(x) if (is.null(x) || isTRUE(x)) NULL else strsplit(x, ",")[[1]]

# Where this script lives -- from Rscript's own --file= argument, so it does
# not matter which directory the job starts in.
.script_path <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[startsWith(a, "--file=")])
  if (length(f)) return(normalizePath(f[1], winslash = "/"))
  of <- tryCatch(sys.frames()[[1]]$ofile, error = function(e) NULL)   # source()
  if (!is.null(of)) return(normalizePath(of, winslash = "/"))
  stop("cannot locate run_benchmark.R -- run it as: Rscript /path/to/run_benchmark.R")
}
SCRIPT <- .script_path()
here   <- dirname(SCRIPT)
for (f in sort(list.files(file.path(here, "R"), pattern = "\\.R$", full.names = TRUE))) source(f)

cfg   <- load_config(getarg("--config", file.path(here, "config.yml")), code_dir = here)
stage <- getarg("--stage", "all")
force <- isTRUE(getarg("--force"))
STAGES <- c("prepare", "method", "collect", "all", "submit", "cibersortx")
if (!stage %in% STAGES) stop("--stage must be one of: ", paste(STAGES, collapse = ", "))

methods     <- enabled_methods(cfg)
if (isTRUE(getarg("--list-methods"))) { cat(paste(methods, collapse = "\n"), "\n", sep = ""); quit(save = "no") }
resolutions <- names(cfg$resolutions)
if (!is.null(csv(getarg("--methods"))))     methods     <- intersect(methods, csv(getarg("--methods")))
if (!is.null(csv(getarg("--resolutions")))) resolutions <- intersect(resolutions, csv(getarg("--resolutions")))
if (!length(methods) && !stage %in% c("collect", "cibersortx"))
  stop("no methods selected -- enable some under methods: in ", cfg$config_file)

say("config: ", cfg$config_file)
say("stage: ", stage, " | methods: ", paste(methods, collapse = ", "),
    " | resolutions: ", paste(resolutions, collapse = ", "))

FITDIR <- file.path(cfg$project$out_dir, "fits")
dir.create(FITDIR, showWarnings = FALSE, recursive = TRUE)
fitfile <- function(m, r) file.path(FITDIR, sprintf("%s__%s.rds", m, r))

RUNNERS <- list(MuSiC = run_music, Bisque = run_bisque, BayesPrism = run_bayesprism,
                COMPASS = run_compass)
# CIBERSORTx is not a run method: --stage cibersortx writes its web-app inputs
# and collect imports the results named in methods$CIBERSORTx$results_files.

# The merged Seurat atlas is the reference for the omnideconv methods. COMPASS
# reads the raw CD4/CD8 atlases itself (build_cell_markers), not the merge.
needs_atlas <- any(methods %in% names(OMNIDECONV_METHODS))

if (stage %in% c("prepare", "all", "submit")) check_inputs(cfg, methods, needs_atlas, resolutions, force = force)

# ===========================================================================
if (stage == "cibersortx") {
  if (isTRUE(getarg("--slurm"))) {
    submit_cibersortx_export(cfg, script = SCRIPT, resolutions = resolutions,
                             force = force, dry_run = isTRUE(getarg("--dry-run")))
    quit(save = "no")
  }
  check_inputs(cfg, character(0), needs_atlas = TRUE, resolutions, force = force)
  say("================  stage: cibersortx (web-app inputs)  ================")
  atlas <- prepare_tcm_atlas(cfg, force = force)
  cx <- cfg$methods$CIBERSORTx
  cfgx <- cfg            # own cell cap and gene space: see R/13_cibersortx.R
  if (!is.null(cx$max_cells_per_state)) cfgx$atlas$max_cells_per_state <- cx$max_cells_per_state
  if (!identical(cx$use_full_genes, FALSE)) cfgx$atlas$gene_subset <- list(mode = "none")
  for (res in resolutions) {
    bulk <- merge_sim_bulk(load_simulation(cfg, res), how = sim_for(cfg, res)$merge %||% "sum")
    slx  <- atlas_slice(atlas, cfgx, res)
    save_libs(cfg, res, slx$lib_per_state)   # mRNA -> cell conversion at collect
    export_cibersortx_inputs(bulk, slx, cfgx, res, force = force)
  }
  say("cibersortx done"); quit(save = "no")
}

# ===========================================================================
if (stage == "submit") {
  submit_slurm(cfg, script = SCRIPT, methods = methods, resolutions = resolutions,
               force = force, dry_run = isTRUE(getarg("--dry-run")))
  quit(save = "no")
}

# ===========================================================================
# per-resolution inputs
#
# Every resolution has its own pseudo-bulk, truth and (for COMPASS) markers,
# taken from sim_for(cfg, res): the shared `simulation:` block with that
# resolution's own `simulation:` overrides applied. They are cached as
# <cache_dir>/bulk_truth_<res>.rds by prepare and read back by the other stages.
# ===========================================================================
bt_file <- function(res) file.path(cfg$project$cache_dir, sprintf("bulk_truth_%s.rds", res))

read_bt <- function(res) {
  f <- bt_file(res)
  if (!file.exists(f)) stop("no cached inputs for resolution '", res,
                            "' -- run --stage prepare first (", f, ")")
  readRDS(f)
}

# ===========================================================================
if (stage %in% c("prepare", "all")) {
  say("================  stage: prepare  ================")
  atlas <- if (needs_atlas) prepare_tcm_atlas(cfg, force = force) else NULL
  if (is.null(atlas)) say("prepare: no method needs the Seurat atlas -- skipping the merge")
  for (res in resolutions) {
    say("----  resolution: ", res)
    sim   <- load_simulation(cfg, res, force = force)
    bulk  <- merge_sim_bulk(sim, how = sim_for(cfg, res)$merge %||% "sum")
    truth <- if (identical(cfg$single_cell$mode, "simulation")) merge_sim_truth(sim)
             else single_cell_truth(cfg, res)
    libs <- NULL
    if (!is.null(atlas)) {
      sl   <- atlas_slice(atlas, cfg, res)
      libs <- sl$lib_per_state
      save_libs(cfg, res, libs)
      miss <- setdiff(rownames(truth), names(libs))
      if (length(miss))
        say(sprintf("prepare[%s]: WARNING %d truth state(s) absent from the atlas labels: %s",
                    res, length(miss), paste(head(miss, 8), collapse = ", ")))
    }
    saveRDS(list(bulk = bulk, truth = truth, lib_per_state = libs), bt_file(res))
    say(sprintf("prepare[%s]: cached bulk %d x %d, truth %d states%s", res,
                nrow(bulk), ncol(bulk), nrow(truth),
                if (is.null(libs)) "" else ", per-state library sizes"))
  }
  if (stage == "prepare") { say("prepare done"); quit(save = "no") }
}

# ===========================================================================
if (stage %in% c("method", "all")) {
  run_methods <- methods
  # the merged atlas is several GB: read it only if a method still to be
  # fitted actually uses it
  uses_atlas <- function(m) m %in% names(OMNIDECONV_METHODS)
  atlas <- NULL

  for (res in resolutions) {
    say("================  resolution: ", res, "  ================")
    todo <- Filter(function(m) force || !file.exists(fitfile(m, res)), run_methods)
    for (m in setdiff(run_methods, todo))
      say("skip ", m, "[", res, "] -- ", basename(fitfile(m, res)), " exists (--force to redo)")
    if (!length(todo)) next

    bulk <- read_bt(res)$bulk
    sl <- list(counts = NULL, meta = NULL, states = NULL, samples = NULL)
    if (any(vapply(todo, uses_atlas, logical(1)))) {
      if (is.null(atlas)) atlas <- prepare_tcm_atlas(cfg, force = FALSE)
      sl <- atlas_slice(atlas, cfg, res)
    }

    for (m in todo) {
      say("---- ", m, " / ", res)
      fit <- tryCatch(
        RUNNERS[[m]](bulk, sl, cfg, res),
        error = function(e) { say("!! ", m, " failed: ", conditionMessage(e)); NULL })
      if (is.null(fit)) next
      saveRDS(fit, fitfile(m, res))
      say(sprintf("%s[%s] done in %.1f min -> %s", m, res, fit$runtime / 60,
                  basename(fitfile(m, res))))
    }
  }
  if (stage == "method") { say("method stage done"); quit(save = "no") }
}

# ===========================================================================
if (stage %in% c("collect", "all")) {
  say("================  stage: collect  ================")
  bts <- lapply(setNames(nm = resolutions), function(r) if (file.exists(bt_file(r))) readRDS(bt_file(r)))
  # CIBERSORTx: the results files named in config become ordinary fit files
  for (res in resolutions) {
    rf <- cfg$methods$CIBERSORTx$results_files[[res]]
    if (!is.null(rf))
      import_cibersortx(rf, res, fitfile("CIBERSORTx", res),
                        states = rownames(bts[[res]]$truth), force = force)
  }

  fits <- list.files(FITDIR, pattern = "\\.rds$", full.names = TRUE)
  fits <- fits[sub("^.*__(.*)\\.rds$", "\\1", basename(fits)) %in% resolutions]
  if (!length(fits)) stop("no fits in ", FITDIR, " for resolution(s) ",
                          paste(resolutions, collapse = ", "), " -- run --stage method first")
  say("collect: ", length(fits), " fit(s)")

  sc_scale <- cfg$scoring$scale %||% 100
  pooled <- list(); persamp <- list(); perstate <- list(); longp <- list()
  setbl  <- list(); cov_all <- list(); cov_state <- list(); cov_cells <- list()

  # per-state mean library size puts mRNA fractions on the cell scale
  .to_cell <- function(p, m, libs) {
    kind <- cfg$methods[[m]]$abundance_kind %||% "cell"
    if (identical(kind, "mrna") && isTRUE(cfg$scoring$convert_mrna_to_cell)) {
      if (is.null(libs)) { say("  ", m, ": no per-state library sizes cached -- scoring unconverted"); return(p) }
      mrna_to_cell_fraction(p, libs)
    } else p
  }

  for (f in fits) {
    fit <- readRDS(f); m <- fit$method; res <- fit$resolution
    if (is.null(bts[[res]])) { say("  skip ", basename(f), " -- no cached truth for '", res, "'"); next }
    truth <- bts[[res]]$truth; libs <- bts[[res]]$lib_per_state %||% read_libs(cfg, res)
    fit$props <- .to_cell(fit$props, m, libs)
    rc <- reconcile_states(fit$props, truth, cfg$scoring$missing_states %||% "zero",
                           label = sprintf("%s[%s]", m, res))
    fit$props <- rc$est; truth <- rc$truth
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
    pl <- score_by_lineage(fit$props, truth, compartments = names(sim_for(cfg, res)$files),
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
      fit$extra[[nm]] <- .to_cell(fit$extra[[nm]], m, libs)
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
