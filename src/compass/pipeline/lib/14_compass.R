# ---------------------------------------------------------------------------
# 14_compass.R -- COMPASS through the Deconv2sc functions (R/Deconv2sc/R)
#
# SIGNATURE: one build_cell_markers() call per (context, resolution) on the
# merged atlas -- every lineage's states at once -- restricted by a filters
# YAML (the context's atlas filter + the reference's state list). Marker genes
# are therefore chosen against ALL states, so CD4 Tem is separated from CD8 Tem
# too; the per-lineage build + mergeMarkers() never compared them.
#
# SIGNAL AMPLIFICATION (marker_pipeline()$mk_deconv) is for REAL bulk only:
#   pseudo-bulk  raw signature, settings$pseudobulk          -> "COMPASS"
#   real bulk    settings$bulk, run twice: raw signature      -> "COMPASS"
#                                and amplified signature      -> "COMPASS_sm"
#
# `markers:` and `marker_pipeline:` in the method config are OVERRIDES ONLY,
# passed by name to build_cell_markers() / marker_pipeline(); anything not
# listed takes the function's own default in R/Deconv2sc/R (the benchmark's
# 14_compass.R does the same).
#
# UNCERTAINTY: cellGeometry's own se() / confint(), as in the benchmark.
# ---------------------------------------------------------------------------

#' Source utils.R, markers.R and deconv.R from the Deconv2sc sources.
#' @param src directory holding them (resolved by the CLI; never guessed here)
compass_load_deconv2sc <- function(src, use_library = FALSE) {
  if (isTRUE(use_library)) {
    suppressPackageStartupMessages(library(Deconv2sc))
    return(invisible("library"))
  }
  if (is.null(src) || !dir.exists(src)) {
    stop(
      "COMPASS: no Deconv2sc sources at '", src %||% "<null>",
      "'. Set deconv2sc_src in the COMPASS method config."
    )
  }
  need <- c("utils.R", "markers.R", "deconv.R")
  miss <- need[!file.exists(file.path(src, need))]
  if (length(miss)) stop("COMPASS: missing ", paste(miss, collapse = ", "), " in ", src)
  suppressPackageStartupMessages({
    library(tidyverse)
    library(cellGeometry)
  })
  for (f in need) source(file.path(src, f))
  say("COMPASS: sourced Deconv2sc from ", src)
  invisible(src)
}

#' Signature from the merged atlas.
#' @param filters_yaml filters YAML (column -> allowed values) or NA
#' @param markers      overrides for build_cell_markers()
#' @param pipeline     overrides for marker_pipeline()
#' @param amplify      also run marker_pipeline() and save its mk_deconv
#' @return list(raw = markers_raw.rds, sm = markers_sm.rds or NULL)
compass_markers_from_atlas <- function(merged_rds, label_col, filters_yaml = NA,
                                       markers = list(), pipeline = list(),
                                       out_dir = ".", resolution = "?", amplify = FALSE) {
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  say(sprintf("COMPASS[%s]: build_cell_markers on the merged atlas (label '%s')", resolution, label_col))
  mk <- do.call(build_cell_markers, c(list(
    sobj.file = merged_rds, label = label_col,
    filters.file = filters_yaml
  ), markers))
  raw <- file.path(out_dir, "markers_raw.rds")
  saveRDS(mk, raw)
  say(sprintf(
    "COMPASS[%s]: raw signature %d marker genes, %d cell types", resolution,
    length(unique(unlist(mk$geneset))), ncol(mk$genemeans)
  ))
  sm <- NULL
  if (isTRUE(amplify)) {
    say("COMPASS[", resolution, "]: marker_pipeline (signal amplification)")
    pipe <- do.call(marker_pipeline, c(list(mk,
      out_dir = out_dir,
      prefix = paste0("markers_", resolution)
    ), pipeline))
    if (length(pipe$dropped)) {
      say(sprintf(
        "COMPASS[%s]: marker_pipeline dropped %d cell type(s): %s",
        resolution, length(pipe$dropped), paste(pipe$dropped, collapse = ", ")
      ))
    }
    sm <- file.path(out_dir, "markers_sm.rds")
    saveRDS(pipe$mk_deconv, sm)
    saveRDS(pipe, file.path(out_dir, "marker_pipeline.rds"))
    say(sprintf(
      "COMPASS[%s]: amplified signature %d marker genes, %d cell types", resolution,
      length(unique(unlist(pipe$mk_deconv$geneset))), ncol(pipe$mk_deconv$genemeans)
    ))
  }
  list(raw = raw, sm = sm)
}

#' Bulk in the layout load_bulk_rnaseq() expects.
compass_bulk_dir <- function(bulk_counts, dir) {
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  save_bulk_rnaseq(as.data.frame(bulk_counts), dir = dir)
  dir
}

#' The bulk being deconvolved: "real" (sequenced bulk RNA-seq) or "pseudo"
#' (a sum of single cells). The older names "bulk" and "pseudobulk" are accepted.
compass_bulk_type <- function(bulk_type) {
  if (missing(bulk_type) || length(bulk_type) != 1 || is.na(bulk_type)) {
    stop("COMPASS: bulk_type must be \"real\" or \"pseudo\"")
  }
  t <- unname(c(real = "real", bulk = "real", pseudo = "pseudo", pseudobulk = "pseudo")[bulk_type])
  if (is.na(t)) stop("COMPASS: bulk_type must be \"real\" or \"pseudo\", not \"", bulk_type, "\"")
  t
}

#' deconvolve() settings for one bulk type: `deconvolve` (shared), overlaid with
#' settings$real or settings$pseudo (older configs: settings$bulk / settings$pseudobulk),
#' overlaid with `overrides` (a test's own settings for that type).
compass_settings <- function(opt, bulk_type, overrides = list()) {
  bulk_type <- compass_bulk_type(bulk_type)
  legacy <- c(real = "bulk", pseudo = "pseudobulk")[[bulk_type]]
  s <- opt$settings[[bulk_type]] %||% opt$settings[[legacy]]
  if (is.null(s)) stop("COMPASS: the method config has no settings$", bulk_type)
  utils::modifyList(utils::modifyList(opt$deconvolve %||% list(), s), overrides %||% list())
}

.compass_fit <- function(markers_rds, bulk_dir, d, path = NA, verbose = TRUE) {
  say(sprintf(
    "COMPASS: deconvolve(convert_bulk='%s', count_space=%s, use_filter=%s, arith_mean=%s, weight_method='%s')",
    d$convert_bulk %||% "none", d$count_space %||% TRUE, d$use_filter, d$arith_mean, d$weight_method %||% "equal"
  ))
  deconvolve(
    cell_markers = markers_rds, bulk_data_dir = bulk_dir, path = path,
    comp_amount = d$comp_amount %||% 1,
    group_comp_amount = d$group_comp_amount %||% 0,
    convert_bulk = d$convert_bulk %||% "none",
    count_space = d$count_space %||% TRUE,
    weight_method = d$weight_method %||% "equal",
    use_filter = d$use_filter,
    arith_mean = d$arith_mean,
    lambda = d$lambda,
    nfolds = d$nfolds %||% 10,
    check_comp = d$check_comp %||% TRUE,
    npass = d$npass %||% 1,
    outlier_method = d$outlier_method %||% "cooks",
    outlier_cutoff = d$outlier_cutoff %||% 1,
    outlier_quantile = d$outlier_quantile %||% 0.9,
    verbose = verbose
  )
}

#' fit$subclass$output is samples x types in CELL COUNTS -> states x samples, sum 1.
.compass_abundance <- function(fit) renorm_cols(t(as.matrix(fit$subclass$output)), total = 1)

#' Uncertainty from cellGeometry's own estimators (shapes verified against
#' cellGeometry 0.6.4; see the benchmark's 14_compass.R for the notes).
#' @return list(se, lower, upper, type, rdf) on the PROPORTION scale
compass_uncertainty <- function(fit, point, level = 0.95, type = "var.e") {
  out_mat <- as.matrix(fit$subclass$output)
  totals <- rowSums(out_mat)[colnames(point)]
  rdf <- nrow(fit$subclass$X) - ncol(fit$subclass$X)
  se_raw <- tryCatch(cellGeometry::se(fit, type = type),
    error = function(e) {
      say(
        "COMPASS: se(type='", type, "') failed -- ",
        conditionMessage(e)
      )
      NULL
    }
  )
  if (is.null(se_raw)) {
    return(NULL)
  }
  se_prop <- sweep(.broadcast_se(se_raw, point), 2, totals, "/")
  ci <- tryCatch(stats::confint(fit, level = level, type = type), error = function(e) NULL)
  bounds <- .compass_ci_to_matrices(ci, point, totals)
  if (is.null(bounds)) {
    fac <- stats::qt(1 - (1 - level) / 2, rdf)
    bounds <- list(lower = pmax(point - fac * se_prop, 0), upper = point + fac * se_prop)
    say(sprintf("COMPASS: confint() unusable; t(%d) approximation from se()", rdf))
  }
  say(sprintf(
    "COMPASS: se type '%s', median %.3f pp, median CI width %.3f pp (rdf %d)",
    type, stats::median(se_prop, na.rm = TRUE) * 100,
    stats::median(bounds$upper - bounds$lower, na.rm = TRUE) * 100, rdf
  ))
  list(se = se_prop, lower = bounds$lower, upper = bounds$upper, type = type, rdf = rdf)
}

.compass_ci_to_matrices <- function(ci, point, totals) {
  if (is.null(ci)) {
    return(NULL)
  }
  .fix <- function(m) {
    m <- as.matrix(m)
    if (!is.null(rownames(m)) && all(rownames(point) %in% colnames(m))) {
      m <- t(m)
    } else if (nrow(m) != nrow(point) && ncol(m) == nrow(point)) {
      m <- t(m)
    }
    if (!identical(dim(m), dim(point))) {
      return(NULL)
    }
    if (!is.null(rownames(m)) && setequal(rownames(m), rownames(point))) {
      m <- m[rownames(point), colnames(point), drop = FALSE]
    } else {
      dimnames(m) <- dimnames(point)
    }
    sweep(m, 2, totals, "/")
  }
  pair <- if (is.list(ci) && all(c("lower", "upper") %in% names(ci))) {
    list(ci$lower, ci$upper)
  } else if (is.list(ci) && length(ci) == 2L) {
    ci
  } else if (is.array(ci) && length(dim(ci)) == 3L && dim(ci)[3] == 2L) {
    list(ci[, , 1], ci[, , 2])
  } else {
    return(NULL)
  }
  lo <- .fix(pair[[1]])
  hi <- .fix(pair[[2]])
  if (is.null(lo) || is.null(hi)) {
    return(NULL)
  }
  list(lower = pmax(pmin(lo, hi), 0), upper = pmax(lo, hi))
}

#' Fit one bulk with a prebuilt signature.
#' @param bulk_kind "pseudobulk" | "bulk" -- picks the deconvolve() settings
#' @param variant   the name the fit is reported under ("COMPASS", "COMPASS_sm")
#' One COMPASS fit.
#' @param bulk_type "real" (sequenced bulk) or "pseudo" (summed single cells): picks
#'   the method config's settings$real or settings$pseudo block. Required.
#' @param overrides deconvolve() settings that replace the config's for this fit.
run_compass_fit <- function(bulk_counts, markers_rds, opt, bulk_type, scoring, work_dir,
                            resolution = "?", variant = "COMPASS", overrides = list()) {
  t0 <- Sys.time()
  bulk_type <- compass_bulk_type(bulk_type)
  bulk_kind <- c(real = "bulk", pseudo = "pseudobulk")[[bulk_type]]   # name kept in the fit record
  mk <- readRDS(markers_rds)
  mg <- unique(unlist(mk$geneset))
  cov <- mean(mg %in% rownames(bulk_counts))
  say(sprintf(
    "%s[%s]: %s settings; %.1f%% of %d signature genes present in the bulk",
    variant, resolution, paste(bulk_type, "bulk"), 100 * cov, length(mg)
  ))
  if (cov < 0.5) warning("COMPASS: under half the signature genes are in the bulk")

  d <- compass_settings(opt, bulk_type, overrides)
  bulk_dir <- compass_bulk_dir(bulk_counts, file.path(work_dir, "bulk"))
  out_path <- file.path(work_dir, "compass")
  dir.create(out_path, showWarnings = FALSE, recursive = TRUE)
  fit <- .compass_fit(markers_rds, bulk_dir, d, path = out_path)
  point <- .compass_abundance(fit)
  unc <- compass_uncertainty(fit, point,
    level = scoring$coverage_level %||% 0.95,
    type  = scoring$se_type %||% "var.e"
  )
  list(
    method = variant, resolution = resolution, bulk_type = bulk_type, bulk_kind = bulk_kind, settings = d,
    props = as_abundance(point, samples = colnames(bulk_counts), method = variant),
    se = unc$se, lower = unc$lower, upper = unc$upper, se_type = unc$type, rdf = unc$rdf,
    markers_rds = markers_rds, signature_gene_coverage = cov, fit = fit,
    runtime = as.numeric(difftime(Sys.time(), t0, units = "secs"))
  )
}
