# ---------------------------------------------------------------------------
# _bootstrap.R -- shared by every step script
#
#   Rscript scripts/<step>.R --params params.json [--lib /extra/R/library] [--key value ...]
#
# params.json holds ONLY that step's settings (written by Nextflow from the
# resolved configs) -- that is what makes the Nextflow cache selective.
# The R library (lib/) is found next to this file; `--lib` puts an extra R
# library first on .libPaths(). Nothing is read from the environment.
# ---------------------------------------------------------------------------
.args <- commandArgs(trailingOnly = TRUE)
getarg <- function(flag, default = NULL) {
  i <- which(.args == flag)
  if (!length(i)) {
    return(default)
  }
  if (i[1] == length(.args) || startsWith(.args[i[1] + 1], "--")) {
    return(TRUE)
  }
  .args[i[1] + 1]
}
#' All values following a flag, up to the next --flag (for file lists).
getargs <- function(flag) {
  i <- which(.args == flag)
  if (!length(i)) {
    return(character(0))
  }
  j <- i[1] + 1
  out <- character(0)
  while (j <= length(.args) && !startsWith(.args[j], "--")) {
    out <- c(out, .args[j])
    j <- j + 1
  }
  out
}

.lib <- getarg("--lib")
if (!is.null(.lib) && !isTRUE(.lib)) .libPaths(c(.lib, .libPaths()))

.this_script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
LIB_DIR <- normalizePath(file.path(dirname(.this_script), "..", "lib"))

#' Source pipeline library files by name.
lib_source <- function(files) for (f in files) source(file.path(LIB_DIR, f))
lib_source(c("00_utils.R", "02_context.R"))

PARAMS <- read_params(getarg("--params", "params.json"))
set.seed(PARAMS$seed %||% 43L)

#' Write a tsv (tibble / data frame) and say so.
write_tsv_out <- function(x, path) {
  readr::write_tsv(x, path)
  say("wrote ", path, " (", nrow(x), " rows)")
  invisible(path)
}
