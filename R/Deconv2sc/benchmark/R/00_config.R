# ---------------------------------------------------------------------------
# 00_config.R -- reading config.yml and resolving its paths
#
# Needs only the yaml package, so install.R can use it on a bare library.
# ---------------------------------------------------------------------------

`%||%` <- function(a, b) if (is.null(a)) b else a

say <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")

# -- paths --------------------------------------------------------------------
#
# ONE rule, applied in ONE place (load_config), so no other code ever joins a
# path onto a root itself:
#
#   * an absolute path (/ix/..., ~/..., C:/...) is used as written
#   * a relative path is relative to the directory that holds config.yml --
#     NOT the directory you launched Rscript from, and not the benchmark code
#
# Which config entries are paths is decided by the key name: any key ending in
# _rds, _dir, _file, _files, _yaml, _src, _path or _lib (or named exactly rds,
# dir, file, files, yaml, src, path, lib) is resolved, including every element
# of a list under such a key (simulation$files$CD4, ...). Name new path
# settings that way and they are handled automatically.

PATH_KEY_RE <- "(^|_)(rds|dir|file|files|yaml|src|path|lib)$"

is_absolute_path <- function(p) grepl("^(/|~|[A-Za-z]:[/\\\\]|\\\\\\\\)", p)

#' Resolve one path against `root`. NULL, NA and "" stay NULL.
resolve_path <- function(p, root) {
  if (is.null(p) || !length(p) || is.na(p[1]) || !nzchar(p[1])) return(NULL)
  p <- path.expand(as.character(p[1]))
  if (!is_absolute_path(p)) p <- file.path(root, p)
  collapse_dots(normalizePath(p, winslash = "/", mustWork = FALSE))
}

#' normalizePath() leaves "a/../b" alone when the path does not exist yet
#' (an output folder about to be created); collapse "." and ".." by hand.
collapse_dots <- function(p) {
  lead <- regmatches(p, regexpr("^(/|[A-Za-z]:/)", p))
  parts <- strsplit(sub("^(/|[A-Za-z]:/)", "", p), "/", fixed = TRUE)[[1]]
  out <- character(0)
  for (x in parts) {
    if (x %in% c("", ".")) next
    if (x == ".." && length(out) && tail(out, 1) != "..") out <- head(out, -1)
    else out <- c(out, x)
  }
  paste0(lead, paste(out, collapse = "/"))
}

#' Walk a config list and resolve every value stored under a path-named key.
resolve_config_paths <- function(x, root) {
  if (!is.list(x) || is.null(names(x))) return(x)
  for (k in names(x)) {
    v <- x[[k]]
    if (grepl(PATH_KEY_RE, k)) {
      if (is.character(v))       x[k] <- list(resolve_path(v, root))
      else if (is.list(v))       x[[k]] <- lapply(v, function(e)
                                   if (is.character(e)) resolve_path(e, root) else e)
    } else if (is.list(v)) {
      x[[k]] <- resolve_config_paths(v, root)
    }
  }
  x
}

#' Read config.yml and resolve every path in it (see the rule above).
#'
#' @param path     config file; relative to the current directory, as usual for
#'                 a command-line argument
#' @param code_dir the benchmark code directory (where run_benchmark.R lives),
#'                 used for defaults that point into the repo
load_config <- function(path, code_dir = NULL) {
  path <- normalizePath(path.expand(path), winslash = "/", mustWork = FALSE)
  if (!file.exists(path)) stop("config file not found: ", path)
  cfg <- yaml::read_yaml(path)
  cfg$config_file <- path
  cfg$root        <- dirname(path)
  cfg$code_dir    <- if (is.null(code_dir)) cfg$root else
                       normalizePath(code_dir, winslash = "/", mustWork = TRUE)
  cfg <- resolve_config_paths(cfg, cfg$root)

  # defaults for path settings left null
  cfg$project$out_dir   <- cfg$project$out_dir   %||% file.path(cfg$root, "results")
  cfg$project$cache_dir <- cfg$project$cache_dir %||% file.path(cfg$root, "cache")
  cfg$atlas$merged_rds  <- cfg$atlas$merged_rds  %||%
                             file.path(cfg$project$cache_dir, "tcm_merged.rds")
  if (!is.null(cfg$methods$CIBERSORTx))
    cfg$methods$CIBERSORTx$export_dir <- cfg$methods$CIBERSORTx$export_dir %||%
                                           file.path(cfg$project$out_dir, "cibersortx_input")
  cfg$slurm$log_dir     <- cfg$slurm$log_dir     %||%
                             file.path(cfg$project$out_dir, "slurm", "logs")

  # an extra R library named in the config goes first on the search path, so
  # packages installed there by install.R are found without R_LIBS
  if (!is.null(cfg$project$r_lib)) {
    dir.create(cfg$project$r_lib, showWarnings = FALSE, recursive = TRUE)
    .libPaths(c(cfg$project$r_lib, .libPaths()))
  }

  dir.create(cfg$project$out_dir,   showWarnings = FALSE, recursive = TRUE)
  dir.create(cfg$project$cache_dir, showWarnings = FALSE, recursive = TRUE)
  set.seed(cfg$project$seed %||% 43L)
  cfg
}

#' Stop early, naming the config key, if an input file the run needs is absent.
#' Better a one-line error at start-up than a failure an hour into a job.
check_inputs <- function(cfg, methods, needs_atlas, resolutions = names(cfg$resolutions),
                         force = FALSE) {
  need <- list()
  for (res in resolutions) {
    own <- !is.null(cfg$resolutions[[res]]$simulation$files)
    fs  <- sim_for(cfg, res)$files
    for (nm in names(fs))
      need[[if (own) sprintf("resolutions$%s$simulation$files$%s", res, nm)
            else paste0("simulation$files$", nm)]] <- fs[[nm]]
    lab <- cfg$atlas$label_cols
    if (needs_atlas && (is.null(lab$cd4[[res]]) || is.null(lab$cd8[[res]])))
      stop("atlas$label_cols has no '", res, "' entry for cd4 and cd8 -- add ",
           "the atlas metadata column for that resolution", call. = FALSE)
  }
  # the raw atlases are read to build the merged cache (when absent, or with
  # --force) and always by COMPASS, which builds its markers from them
  if ("COMPASS" %in% methods ||
      (needs_atlas && (force || !file.exists(cfg$atlas$merged_rds)))) {
    need[["atlas$cd4_rds"]] <- cfg$atlas$cd4_rds
    need[["atlas$cd8_rds"]] <- cfg$atlas$cd8_rds
  }
  if ("COMPASS" %in% methods && !is.null(cfg$methods$COMPASS$context_yaml))
    need[["methods$COMPASS$context_yaml"]] <- cfg$methods$COMPASS$context_yaml
  if (any(methods %in% OMNIDECONV_METHODS) &&
      identical(cfg$omnideconv$load %||% "source", "source"))
    need[["omnideconv$src"]] <- cfg$omnideconv$src
  missing <- Filter(function(p) is.null(p) || !file.exists(p), need)
  if (length(missing))
    stop("input(s) not found -- fix these in ", cfg$config_file, ":\n",
         paste(sprintf("  %-32s %s", names(missing),
                       vapply(missing, function(p) p %||% "<null>", "")), collapse = "\n"),
         call. = FALSE)
  invisible(TRUE)
}
