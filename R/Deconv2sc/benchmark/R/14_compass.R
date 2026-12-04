# ---------------------------------------------------------------------------
# 14_compass.R -- COMPASS, through the Deconv2sc convenience functions
#
# Two routes to the signature matrix, set by methods$COMPASS$markers_source:
#
#   "simulation"  (default) merge the cellMarkers objects the simulation files
#                 already carry ($mk_d1), via cellGeometry::mergeMarkers.
#                 Free, and guarantees the signature is the one the pseudo-bulk
#                 was generated against.
#
#   "seurat"      rebuild from the raw TCM atlases, as run.Rmd does:
#                   build_cell_markers(CD4.rds, label, filters.file)   utils.R
#                   build_cell_markers(CD8.rds, label, filters.file)   utils.R
#                   cellGeometry::mergeMarkers(cd4, cd8, "none")
#                   marker_pipeline(tcm)$mk_deconv                     markers.R
#                 Hours of compute and ~64 GB; use it when the context filter or
#                 the label column differs from what the collaborator ran.
#
# Either way the fit goes through deconvolve() (deconv.R).
#
# ---------------------------------------------------------------------------
# UNCERTAINTY: cellGeometry's own standard errors, no resampling
#
#   se(fit, type = "var.e")  is the package default and the type its docs call
#     the most accurate. It returns ONE SE PER CELL SUBCLASS, pooled over
#     samples, on the CELL COUNT scale.
#   se(fit, type = "OLS" | "HC0" | "HC2" | "HC3")  returns a per-subclass,
#     per-sample matrix -- more granular, and per the docs considerably noisier.
#   confint(fit, level, type)  builds intervals for all samples from those SEs.
#
# scoring$se_type selects. These feed both the error bars in fig_compass_se.png
# and the coverage table, and they are the reason COMPASS output can seed a
# downstream prior -- a point estimate alone cannot.
#
# ---------------------------------------------------------------------------
# PSEUDO-BULK SETTINGS
#
# The collaborator's fit was
#   deconvolute(mk, test = sim_bulk, count_space = TRUE, weight_method = "equal",
#               use_filter = FALSE, arith_mean = TRUE, check_comp = TRUE)
# deconvolve() previously hardcoded use_filter = TRUE / arith_mean = FALSE, the
# real-bulk settings. They are now passthrough arguments in ../R/deconv.R
# (defaults there unchanged, so other callers are unaffected) and this pipeline
# sets them to the pseudo-bulk values in config.yml:
#   methods$COMPASS$deconvolve: {use_filter: false, arith_mean: true}
# Flip them back for real bulk.
# ---------------------------------------------------------------------------


.compass_load_deconv2sc <- function(cfg) {
  opt <- cfg$methods$COMPASS
  if (isTRUE(opt$use_library)) {
    suppressPackageStartupMessages(library(Deconv2sc)); return(invisible("library"))
  }
  src <- normalizePath(opt$deconv2sc_src %||% file.path(cfg$root, "..", "R"),
                       mustWork = FALSE)
  if (!dir.exists(src))
    stop("COMPASS: no Deconv2sc sources at '", src,
         "'. Set methods$COMPASS$deconv2sc_src in config.yml.")
  need <- c("utils.R", "markers.R", "deconv.R")
  miss <- need[!file.exists(file.path(src, need))]
  if (length(miss)) stop("COMPASS: missing ", paste(miss, collapse = ", "), " in ", src)
  suppressPackageStartupMessages({ library(tidyverse); library(cellGeometry) })
  for (f in need) source(file.path(src, f))
  say("COMPASS: sourced Deconv2sc from ", src)
  invisible(src)
}


# -- signature matrix -------------------------------------------------------
#' @return path to the markers RDS deconvolve() consumes
compass_build_markers <- function(cfg, resolution, sim = NULL, force = FALSE) {
  opt <- cfg$methods$COMPASS
  out <- file.path(cfg$project$cache_dir, "compass", resolution)
  rds <- file.path(out, "markers.rds")
  if (!force && file.exists(rds)) {
    say("COMPASS[", resolution, "]: reusing cached markers")
    return(rds)
  }
  dir.create(out, showWarnings = FALSE, recursive = TRUE)

  if (identical(opt$markers_source %||% "simulation", "simulation")) {
    if (is.null(sim)) stop("COMPASS: markers_source='simulation' needs the simulation object")
    say("COMPASS[", resolution, "]: merging the simulation's own cellMarkers")
    mk <- merge_sim_markers(sim, transform = opt$markers$merge_transform %||% "none")
    saveRDS(mk, rds)
    say(sprintf("COMPASS[%s]: %d marker genes, %d cell types -> %s",
                resolution, length(unlist(mk$geneset)),
                ncol(mk$genemeans_filtered), rds))
    return(rds)
  }

  # ---- rebuild from the raw atlases ----
  ctx <- opt$context_yaml
  if (is.null(ctx)) { ctx <- NA; say("COMPASS: context_yaml null -- no cell filtering") }
  else {
    ctx <- file.path(cfg$root, ctx)
    if (!file.exists(ctx))
      stop("COMPASS: context_yaml '", ctx, "' not found. Point it at your filters ",
           "YAML (metadata column -> allowed values) or set it to null.")
    ctx <- normalizePath(ctx)
  }
  mko <- opt$markers %||% list()
  lab <- cfg$atlas$label_cols

  .build <- function(file, label, tag) {
    say(sprintf("COMPASS[%s]: cellMarkers on %s (label '%s')", resolution, tag, label))
    build_cell_markers(sobj.file = file, label = label, path = NA, filters.file = ctx,
                       nsubclass     = mko$nsubclass     %||% 25,
                       expfilter     = mko$expfilter     %||% 0.5,
                       noisefilter   = mko$noisefilter   %||% 2,
                       noisefraction = mko$noisefraction %||% 0.25,
                       min_cells     = mko$min_cells     %||% 1,
                       dual_mean     = mko$dual_mean     %||% TRUE,
                       meanFUN       = mko$meanFUN       %||% "logmean",
                       assay = cfg$atlas$assay %||% "RNA",
                       layer = mko$layer %||% "counts",
                       sliceMem = mko$sliceMem %||% 16,
                       cores = mko$cores %||% NA, verbose = TRUE)
  }
  cd4 <- .build(cfg$atlas$cd4_rds, lab$cd4[[resolution]], "CD4")
  cd8 <- .build(cfg$atlas$cd8_rds, lab$cd8[[resolution]], "CD8")
  say("COMPASS[", resolution, "]: mergeMarkers(CD4, CD8)")
  tcm <- cellGeometry::mergeMarkers(mk1 = cd4, mk2 = cd8,
                                    transform = mko$merge_transform %||% "none")
  rm(cd4, cd8); gc(verbose = FALSE)

  pipe <- marker_pipeline(tcm, out_dir = out, prefix = paste0("markers_", resolution))
  if (length(pipe$dropped))
    say(sprintf("COMPASS[%s]: marker_pipeline dropped %d cell type(s): %s",
                resolution, length(pipe$dropped), paste(pipe$dropped, collapse = ", ")))
  saveRDS(pipe$mk_deconv, rds)
  saveRDS(pipe, file.path(out, "marker_pipeline.rds"))
  rds
}


# -- bulk in the layout load_bulk_rnaseq() expects --------------------------
compass_bulk_dir <- function(bulk_counts, cfg, resolution) {
  opt <- cfg$methods$COMPASS
  if (!is.null(opt$bulk_dir))
    return(normalizePath(file.path(cfg$root, opt$bulk_dir), mustWork = TRUE))
  d <- file.path(cfg$project$cache_dir, "compass", resolution, "bulk")
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
  f <- file.path(d, "counts.csv")
  if (!file.exists(f) || isTRUE(opt$force_bulk)) {
    save_bulk_rnaseq(as.data.frame(bulk_counts), dir = d)
    say("COMPASS[", resolution, "]: wrote ", f)
  } else say("COMPASS[", resolution, "]: reusing ", f)
  d
}


# -- the fit ----------------------------------------------------------------
.compass_fit <- function(markers_rds, bulk_dir, opt, path = NA, verbose = TRUE) {
  d <- opt$deconvolve %||% list()
  say(sprintf("COMPASS: deconvolve(use_filter=%s, arith_mean=%s, weight_method='%s')",
              d$use_filter %||% FALSE, d$arith_mean %||% TRUE,
              d$weight_method %||% "equal"))
  deconvolve(cell_markers = markers_rds, bulk_data_dir = bulk_dir, path = path,
             comp_amount       = d$comp_amount       %||% 1,
             group_comp_amount = d$group_comp_amount %||% 0,
             convert_bulk      = d$convert_bulk      %||% "none",
             # the pseudo-bulk settings, now passthrough arguments in deconv.R
             count_space       = d$count_space       %||% TRUE,
             weight_method     = d$weight_method     %||% "equal",
             use_filter        = d$use_filter        %||% FALSE,
             arith_mean        = d$arith_mean        %||% TRUE,
             lambda            = d$lambda,
             nfolds            = d$nfolds            %||% 10,
             check_comp        = d$check_comp        %||% TRUE,
             npass             = d$npass             %||% 1,
             outlier_method    = d$outlier_method    %||% "cooks",
             outlier_cutoff    = d$outlier_cutoff    %||% 1,
             outlier_quantile  = d$outlier_quantile  %||% 0.9,
             verbose = verbose, save_markers = FALSE)
}

#' fit$subclass$output is samples x types in CELL COUNTS.
#' Benchmark contract is states x samples summing to 1.
.compass_abundance <- function(fit) renorm_cols(t(as.matrix(fit$subclass$output)), total = 1)


# -- standard errors --------------------------------------------------------
#' Uncertainty from cellGeometry's own estimators.
#'
#' Verified against the cellGeometry 0.6.4 source (R/rstudent.R) and run against
#' the real deconv objects in the simulation files, so the shapes below are
#' observed, not assumed:
#'
#'   se(fit, "var.e")            named numeric vector, length K, names = subclasses
#'   se(fit, "OLS"|"HC0".."HC3") matrix, samples x subclasses
#'   confint(fit, level, type)   LIST of 2 matrices, each samples x subclasses,
#'                               named "0.025 %" / "0.975 %" -- NOT lower/upper
#'   interval half-width         qt(a, rdf) * se,  rdf = nrow(X) - ncol(X)
#'                               (a t quantile, not normal: 1.9707 vs 1.9600 at
#'                                rdf = 223, so a qnorm fallback is ~0.5% narrow)
#'
#' @return list(se, lower, upper, type, rdf) -- all matrices states x samples on
#'   the PROPORTION scale
compass_uncertainty <- function(fit, point, level = 0.95, type = "var.e") {
  out_mat <- as.matrix(fit$subclass$output)        # samples x states, cell counts
  totals  <- rowSums(out_mat)                      # total counts per sample
  totals  <- totals[colnames(point)]
  rdf     <- nrow(fit$subclass$X) - ncol(fit$subclass$X)

  se_raw <- tryCatch(cellGeometry::se(fit, type = type),
                     error = function(e) { say("COMPASS: se(type='", type, "') failed -- ",
                                               conditionMessage(e)); NULL })
  if (is.null(se_raw)) return(NULL)

  se_cnt  <- .broadcast_se(se_raw, point)          # counts scale, states x samples
  se_prop <- sweep(se_cnt, 2, totals, "/")         # -> proportions; see 22_coverage.R

  ci     <- tryCatch(stats::confint(fit, level = level, type = type),
                     error = function(e) NULL)
  bounds <- .compass_ci_to_matrices(ci, point, totals)
  if (is.null(bounds)) {
    # same t quantile cellGeometry uses, so the fallback matches rather than
    # quietly narrowing the interval
    fac <- stats::qt(1 - (1 - level) / 2, rdf)
    bounds <- list(lower = pmax(point - fac * se_prop, 0), upper = point + fac * se_prop)
    say(sprintf("COMPASS: confint() unusable; t(%d) approximation from se()", rdf))
  }
  say(sprintf("COMPASS: se type '%s', median %.3f pp, median CI width %.3f pp (rdf %d)",
              type, stats::median(se_prop, na.rm = TRUE) * 100,
              stats::median(bounds$upper - bounds$lower, na.rm = TRUE) * 100, rdf))
  list(se = se_prop, lower = bounds$lower, upper = bounds$upper,
       type = type, rdf = rdf)
}

#' Coerce confint()'s return into two states x samples proportion matrices.
#' Accepts the real shape (a 2-element list taken IN ORDER, because the names
#' are percentile labels) and a couple of plausible alternatives.
.compass_ci_to_matrices <- function(ci, point, totals) {
  if (is.null(ci)) return(NULL)
  .fix <- function(m) {
    m <- as.matrix(m)
    # orient by dimnames, not by comparing dimensions -- K and J can coincide
    if (!is.null(rownames(m)) && all(rownames(point) %in% colnames(m))) m <- t(m)
    else if (nrow(m) != nrow(point) && ncol(m) == nrow(point)) m <- t(m)
    if (!identical(dim(m), dim(point))) return(NULL)
    if (!is.null(rownames(m)) && setequal(rownames(m), rownames(point)))
      m <- m[rownames(point), colnames(point), drop = FALSE]
    else dimnames(m) <- dimnames(point)
    sweep(m, 2, totals, "/")
  }
  pair <- if (is.list(ci) && all(c("lower", "upper") %in% names(ci))) {
    list(ci$lower, ci$upper)
  } else if (is.list(ci) && length(ci) == 2L) {
    ci                                   # "0.025 %" / "0.975 %", in order
  } else if (is.array(ci) && length(dim(ci)) == 3L && dim(ci)[3] == 2L) {
    list(ci[, , 1], ci[, , 2])
  } else return(NULL)

  lo <- .fix(pair[[1]]); hi <- .fix(pair[[2]])
  if (is.null(lo) || is.null(hi)) return(NULL)
  list(lower = pmax(pmin(lo, hi), 0), upper = pmax(lo, hi))
}


# ===========================================================================
run_compass <- function(bulk_counts, sl, cfg, resolution, sim = NULL) {
  t0  <- Sys.time()
  opt <- cfg$methods$COMPASS
  .compass_load_deconv2sc(cfg)

  markers_rds <- compass_build_markers(cfg, resolution, sim = sim,
                                       force = isTRUE(opt$force_markers))
  bulk_dir    <- compass_bulk_dir(bulk_counts, cfg, resolution)

  out_path <- file.path(cfg$project$out_dir, "compass", resolution)
  dir.create(out_path, showWarnings = FALSE, recursive = TRUE)

  fit   <- .compass_fit(markers_rds, bulk_dir, opt, path = out_path)
  point <- .compass_abundance(fit)
  say(sprintf("COMPASS[%s]: %d cell types x %d samples",
              resolution, nrow(point), ncol(point)))

  unc <- compass_uncertainty(fit, point,
                             level = cfg$scoring$coverage_level %||% 0.95,
                             type  = cfg$scoring$se_type %||% "var.e")

  list(method = "COMPASS", resolution = resolution,
       props = as_abundance(point, samples = colnames(bulk_counts), method = "COMPASS"),
       se = unc$se, lower = unc$lower, upper = unc$upper,
       se_type = unc$type, rdf = unc$rdf,
       markers_rds = markers_rds, fit = fit,
       runtime = as.numeric(difftime(Sys.time(), t0, units = "secs")))
}
