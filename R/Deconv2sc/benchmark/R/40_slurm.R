# ---------------------------------------------------------------------------
# 40_slurm.R -- write and submit the Slurm jobs from R
#
#   Rscript run_benchmark.R --config /abs/config.yml --stage submit [--dry-run]
#
# Writes one plain sbatch script per job into <out_dir>/slurm/ and submits
# them chained:
#
#   prepare --afterok--> one job per method --afterany--> collect
#
# Every script is self-contained: absolute path to run_benchmark.R, absolute
# path to the config, the method name on the Rscript command line. Nothing is
# passed through the environment (no --export, no BENCH_DIR/METHOD/FORCE), so
# a script can be read, edited, or re-submitted by hand with plain `sbatch`.
#
# Everything cluster-specific lives in config.yml under slurm:
#   account / partition   -> #SBATCH -A / -p        (null to omit; any job's
#                            resources can carry its own `partition`)
#   setup                 -> shell lines run before R (module load, pixi, ...)
#   rscript               -> the command that runs R (default "Rscript")
#   resources             -> time / mem / cpus per stage and per method
#   extra_sbatch          -> any other #SBATCH lines, verbatim
# ---------------------------------------------------------------------------

.slurm_resources <- function(cfg, job) {
  defaults <- list(
    prepare    = list(time = "04:00:00", mem = "96G", cpus = 4),
    collect    = list(time = "00:30:00", mem = "8G",  cpus = 1),
    # build_cell_markers on both raw atlases: matches parameters/build_TCM.sh
    COMPASS    = list(time = "04:00:00", mem = "512G", cpus = 12),
    cibersortx = list(time = "02:00:00", mem = "96G", cpus = 2),
    MuSiC      = list(time = "03:00:00", mem = "64G", cpus = 4),
    Bisque     = list(time = "02:00:00", mem = "48G", cpus = 2),
    BayesPrism = list(time = "12:00:00", mem = "96G", cpus = 8),
    .default   = list(time = "02:00:00", mem = "32G", cpus = 2))
  r <- utils::modifyList(defaults[[job]] %||% defaults$.default,
                         cfg$slurm$resources[[job]] %||% list())
  # BayesPrism's core count is set once, in its own args; ask Slurm for the same
  if (identical(job, "BayesPrism") && !is.null(cfg$methods$BayesPrism$args$n_cores) &&
      is.null(cfg$slurm$resources$BayesPrism$cpus))
    r$cpus <- cfg$methods$BayesPrism$args$n_cores
  r
}

.sbatch_script <- function(cfg, job, rargs, script) {
  r   <- .slurm_resources(cfg, job)
  sl  <- cfg$slurm %||% list()
  log <- file.path(cfg$slurm$log_dir, paste0("bm-", job, "_%j.out"))
  q   <- function(x) shQuote(x, type = "sh")
  c("#!/bin/bash",
    paste0("#SBATCH --job-name=bm-", job),
    paste0("#SBATCH --output=", log),
    paste0("#SBATCH --error=",  log),
    paste0("#SBATCH --time=", r$time),
    paste0("#SBATCH --mem=",  r$mem),
    paste0("#SBATCH --cpus-per-task=", r$cpus),
    if (!is.null(sl$account))   paste0("#SBATCH --account=",   sl$account),
    if (!is.null(r$partition %||% sl$partition))
      paste0("#SBATCH --partition=", r$partition %||% sl$partition),
    if (length(sl$extra_sbatch)) paste0("#SBATCH ", unlist(sl$extra_sbatch)),
    "",
    "# written by run_benchmark.R --stage submit; safe to edit or re-submit",
    "set -euo pipefail",
    unlist(sl$setup),
    "",
    paste(sl$rscript %||% "Rscript", q(script), "--config", q(cfg$config_file),
          paste(rargs, collapse = " ")),
    "")
}

.sbatch <- function(file, dep = NULL) {
  a <- c("--parsable", if (!is.null(dep)) paste0("--dependency=", dep), shQuote(file))
  out <- suppressWarnings(system2("sbatch", a, stdout = TRUE, stderr = TRUE))
  st  <- attr(out, "status")
  if (!is.null(st) && st != 0) stop("sbatch failed for ", file, ":\n", paste(out, collapse = "\n"))
  sub(";.*$", "", trimws(out[length(out)]))         # "jobid[;cluster]"
}

submit_slurm <- function(cfg, script, methods, resolutions, force = FALSE, dry_run = FALSE) {
  jobdir <- file.path(cfg$project$out_dir, "slurm")
  dir.create(jobdir, showWarnings = FALSE, recursive = TRUE)
  dir.create(cfg$slurm$log_dir, showWarnings = FALSE, recursive = TRUE)
  if (!dry_run && !nzchar(Sys.which("sbatch")))
    stop("sbatch not found on this machine -- run --stage submit on a Slurm login node, ",
         "or add --dry-run to just write the scripts")

  res_arg <- paste("--resolutions", paste(resolutions, collapse = ","))
  frc     <- if (force) "--force" else NULL

  run_m <- methods
  # a cached fit means nothing to do for that method, unless --force
  if (!force) {
    done <- vapply(run_m, function(m)
      all(file.exists(file.path(cfg$project$out_dir, "fits",
                                sprintf("%s__%s.rds", m, resolutions)))), logical(1))
    if (any(done)) say("submit: already fitted, not resubmitted: ",
                       paste(run_m[done], collapse = ", "), " (--force to redo)")
    run_m <- run_m[!done]
  }

  jobs <- list(list(job = "prepare",
                    args = c("--stage prepare --methods", paste(methods, collapse = ","),
                             res_arg, frc)))
  for (m in run_m)
    jobs[[length(jobs) + 1]] <- list(job = m, args = c("--stage method --methods", m, res_arg, frc))
  jobs[[length(jobs) + 1]] <- list(job = "collect", args = "--stage collect")

  files <- character(0)
  for (j in jobs) {
    f <- file.path(jobdir, paste0(j$job, ".sbatch"))
    writeLines(.sbatch_script(cfg, j$job, j$args, script), f)
    Sys.chmod(f, "0755")
    files[j$job] <- f
  }
  say("submit: wrote ", length(files), " script(s) to ", jobdir)
  if (dry_run) {
    for (f in files) say("  ", f)
    say("dry run -- nothing submitted. Submit by hand in this order with ",
        "--dependency, or rerun without --dry-run.")
    return(invisible(files))
  }

  ids  <- character(0)
  prep <- .sbatch(files[["prepare"]]); ids["prepare"] <- prep
  say(sprintf("  %-11s -> %s", "prepare", prep))
  for (m in run_m) {
    ids[m] <- .sbatch(files[[m]], dep = paste0("afterok:", prep))
    r <- .slurm_resources(cfg, m)
    say(sprintf("  %-11s -> %s   (%s, %s, %s cpus)", m, ids[m], r$time, r$mem, r$cpus))
  }
  after <- if (length(run_m)) paste0("afterany:", paste(ids[run_m], collapse = ":"))
           else paste0("afterok:", prep)
  ids["collect"] <- .sbatch(files[["collect"]], dep = after)
  say(sprintf("  %-11s -> %s   (%s)", "collect", ids["collect"], after))
  say("logs: ", cfg$slurm$log_dir)
  writeLines(sprintf("%s\t%s", names(ids), ids), file.path(jobdir, "last_submission.tsv"))
  invisible(ids)
}

#' --stage cibersortx --slurm: the web-app export as one standalone job.
submit_cibersortx_export <- function(cfg, script, resolutions, force = FALSE, dry_run = FALSE) {
  jobdir <- file.path(cfg$project$out_dir, "slurm")
  dir.create(jobdir, showWarnings = FALSE, recursive = TRUE)
  dir.create(cfg$slurm$log_dir, showWarnings = FALSE, recursive = TRUE)
  f <- file.path(jobdir, "cibersortx.sbatch")
  writeLines(.sbatch_script(cfg, "cibersortx",
                            c("--stage cibersortx --resolutions", paste(resolutions, collapse = ","),
                              if (force) "--force"), script), f)
  Sys.chmod(f, "0755")
  if (dry_run) { say("dry run -- wrote ", f); return(invisible(f)) }
  if (!nzchar(Sys.which("sbatch"))) stop("sbatch not found -- add --dry-run to just write ", f)
  say("cibersortx -> ", .sbatch(f), "   logs: ", cfg$slurm$log_dir)
}
