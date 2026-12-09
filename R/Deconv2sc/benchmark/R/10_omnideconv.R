# ---------------------------------------------------------------------------
# 10_omnideconv.R -- MuSiC, Bisque and BayesPrism through omnideconv
#
# Every reference-based comparator goes through omnideconv's own
# deconvolute(), so the method calls, their defaults and their input
# conventions are omnideconv's, not ours. This file only shapes the inputs
# (genes x cells reference, genes x samples bulk, a label and a batch vector)
# and reshapes the output into the benchmark's states x samples contract.
#
#   omnideconv::deconvolute(bulk_gene_expression, model = NULL, method,
#                           single_cell_object, cell_type_annotations,
#                           batch_ids, ...)          -> samples x cell types
#
# Anything under methods$<METHOD>$args in config.yml is passed straight
# through as `...` to the method wrapper (deconvolute_music(),
# deconvolute_bisque(), deconvolute_bayesprism()), using omnideconv's argument
# names -- e.g. n_cores, apply_bayes_prism_filtering, use_overlap.
#
# ---------------------------------------------------------------------------
# HOW omnideconv IS LOADED  (omnideconv$load in config.yml)
#
#   "source"  (default) source omnideconv's R files from a git clone
#             (omnideconv$src), without loading the package namespace.
#   "package" library(omnideconv), the normal installed package.
#
# Why "source" is the default: omnideconv's .onLoad() runs every time the
# package loads, and it installs Miniconda if none is found, creates an
# `r-omnideconv` conda env, rewrites PATH and RETICULATE_PYTHON, and may pip
# install anndata. That is for its Python methods (Scaden, AutoGeneS); MuSiC,
# Bisque and BayesPrism are pure R and need none of it, and on a cluster it
# means network access and a hidden Python stack at job start. Sourcing runs
# the identical R code (same files, pinned commit) with none of that.
#
# Either way, the method packages must be omnideconv's pinned versions --
# install.R does this:
#   MuSiC      omnideconv/MuSiC  (0.3.0; the ExpressionSet API omnideconv calls.
#              Upstream xuranw/MuSiC >= 1.0 takes a SingleCellExperiment and
#              will NOT work with omnideconv's wrapper.)
#   Bisque     cozygene/bisque   (BisqueRNA 1.0.5)
#   BayesPrism omnideconv/BayesPrism, which needs NMF >= 0.30.4.900 from
#              renozao/NMF@devel -- CRAN's NMF 0.21 fails at install.
# ---------------------------------------------------------------------------

OMNIDECONV_METHODS <- c(MuSiC = "music", Bisque = "bisque", BayesPrism = "bayesprism")

# package each method needs at run time, checked before calling omnideconv so
# that a missing package is a clear error rather than omnideconv's
# check_and_install() trying to install from GitHub inside a batch job
.OMNI_PKGS <- list(music      = c("MuSiC", "Biobase"),
                   bisque     = c("BisqueRNA", "Biobase"),
                   bayesprism = c("BayesPrism"))

# omnideconv files needed for these three methods in "source" mode
.OMNI_FILES <- c("helper.R", "data_processing.R", "deconvolution_algorithms.R",
                 "MuSiC.R", "bisque.R", "BayesPrism.R")

.omni_cache <- new.env(parent = emptyenv())

#' Load omnideconv once per R session; returns list(deconvolute, version).
omnideconv_api <- function(cfg) {
  if (!is.null(.omni_cache$api)) return(.omni_cache$api)
  mode <- cfg$omnideconv$load %||% "source"

  if (identical(mode, "package")) {
    if (!requireNamespace("omnideconv", quietly = TRUE))
      stop("omnideconv$load is 'package' but omnideconv is not installed; ",
           "run install.R or set omnideconv$load: source")
    api <- list(deconvolute = omnideconv::deconvolute,
                version = paste0("package ", utils::packageVersion("omnideconv")))

  } else if (identical(mode, "source")) {
    src <- cfg$omnideconv$src
    rdir <- if (!is.null(src) && dir.exists(file.path(src, "R"))) file.path(src, "R") else src
    miss <- .OMNI_FILES[!file.exists(file.path(rdir %||% "", .OMNI_FILES))]
    if (is.null(src) || length(miss))
      stop("omnideconv$src ('", src %||% "<null>", "') is not an omnideconv clone",
           if (length(miss)) paste0(" -- missing ", paste(miss, collapse = ", ")),
           ". Run install.R, or point omnideconv$src at a clone of ",
           "https://github.com/omnideconv/omnideconv")
    env <- new.env(parent = globalenv())
    for (f in .OMNI_FILES) sys.source(file.path(rdir, f), envir = env, keep.source = FALSE)
    commit <- tryCatch(
      suppressWarnings(system2("git", c("-C", shQuote(src), "rev-parse", "--short", "HEAD"),
                               stdout = TRUE, stderr = FALSE))[1],
      error = function(e) NA_character_)
    api <- list(deconvolute = env$deconvolute,
                version = sprintf("source %s @ %s", src, commit %||% "?"))

  } else stop("omnideconv$load must be 'source' or 'package', not '", mode, "'")

  say("omnideconv: ", api$version)
  .omni_cache$api <- api
  api
}

#' Run one omnideconv method on a reference slice.
#'
#' @param method one of names(OMNIDECONV_METHODS)
#' @param sl     atlas_slice() output: counts (genes x cells), meta$state,
#'               meta$subject
run_omnideconv <- function(method, bulk_counts, sl, cfg, resolution) {
  key <- OMNIDECONV_METHODS[[method]]
  opt <- cfg$methods[[method]] %||% list()
  t0  <- Sys.time()

  pk <- .OMNI_PKGS[[key]]
  miss <- pk[!vapply(pk, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss))
    stop(method, " needs package(s) ", paste(miss, collapse = ", "),
         " -- run install.R (see the header of R/10_omnideconv.R for which fork)")
  api <- omnideconv_api(cfg)

  feat <- intersect(rownames(sl$counts), rownames(bulk_counts))
  if (length(feat) < 50) stop(method, ": only ", length(feat),
                              " genes shared between reference and bulk")
  sc   <- as.matrix(sl$counts[feat, , drop = FALSE])
  meta <- sl$meta
  nz   <- colSums(sc) > 0              # empty cells break the regressions
  if (any(!nz)) {
    say(sprintf("%s[%s]: dropping %d all-zero cells", method, resolution, sum(!nz)))
    sc <- sc[, nz, drop = FALSE]; meta <- meta[nz, , drop = FALSE]
  }
  storage.mode(sc) <- "double"
  bulk <- as.matrix(bulk_counts[feat, , drop = FALSE])
  storage.mode(bulk) <- "double"

  # MuSiC and Bisque model between-subject variance; omnideconv requires a
  # batch vector for both. BayesPrism takes none.
  batch <- if (key %in% c("music", "bisque")) as.character(meta$subject) else NULL
  if (!is.null(batch)) {
    nb <- tapply(batch, meta$state, function(b) length(unique(b)))
    if (any(nb < 2))
      say(sprintf("%s[%s]: WARNING %d state(s) occur in only one %s: %s",
                  method, resolution, sum(nb < 2), cfg$atlas$sample_col %||% "batch",
                  paste(names(nb)[nb < 2], collapse = ", ")))
  }

  say(sprintf("%s[%s]: omnideconv '%s' on %d genes x %d cells, %d states, %d bulk samples",
              method, resolution, key, nrow(sc), ncol(sc),
              length(unique(meta$state)), ncol(bulk)))

  # BayesPrism's n_cores > 1 starts fresh R worker processes (snowfall, SOCK)
  # that each run require("BayesPrism"). A fresh process sees only R's default
  # libraries, so if the packages live in project$r_lib the workers cannot find
  # them. Hand this session's library paths to the children for the duration of
  # the call -- internal plumbing, set from the config, restored afterwards.
  old_libs <- Sys.getenv("R_LIBS", unset = NA)
  Sys.setenv(R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))
  on.exit(if (is.na(old_libs)) Sys.unsetenv("R_LIBS") else Sys.setenv(R_LIBS = old_libs),
          add = TRUE)

  res <- do.call(api$deconvolute, c(
    list(bulk_gene_expression  = bulk,
         model                 = NULL,
         method                = key,
         single_cell_object    = sc,
         cell_type_annotations = as.character(meta$state),
         batch_ids             = batch,
         normalize_results     = FALSE,
         verbose               = isTRUE(opt$verbose)),
    opt$args %||% list()))

  # omnideconv returns samples x cell types
  props <- as_abundance(t(res), samples = colnames(bulk), method = method)

  list(method = method, resolution = resolution,
       props = props, draws = NULL, native_bulk = NULL, extra = NULL,
       engine = paste("omnideconv", api$version),
       runtime = as.numeric(difftime(Sys.time(), t0, units = "secs")))
}

run_music      <- function(bulk_counts, sl, cfg, resolution)
  run_omnideconv("MuSiC", bulk_counts, sl, cfg, resolution)
run_bisque     <- function(bulk_counts, sl, cfg, resolution)
  run_omnideconv("Bisque", bulk_counts, sl, cfg, resolution)
run_bayesprism <- function(bulk_counts, sl, cfg, resolution)
  run_omnideconv("BayesPrism", bulk_counts, sl, cfg, resolution)
