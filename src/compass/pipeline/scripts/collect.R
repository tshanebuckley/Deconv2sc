#!/usr/bin/env Rscript
# collect.R -- score one context's fits, write tables and figures
#   Rscript collect.R --params params.json --fits a.fit.rds b.fit.rds ...
#                     --truths depth1=truth.rds ... [--libs depth1=lib.rds ...]
# params: context, scoring, abundance_kind {method: kind}, compartments
# writes: metrics_*.csv, coverage_*.csv, fig_*.png (into the task directory)
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "_bootstrap.R"))
lib_source(c("21_metrics.R", "22_coverage.R", "30_figures.R", "31_collect.R"))

p <- PARAMS
.kv <- function(x) {                      # "res=path" -> named list of paths
  if (!length(x)) return(list())
  stats::setNames(as.list(sub("^[^=]+=", "", x)), sub("=.*$", "", x))
}
truth <- lapply(.kv(getargs("--truths")), readRDS)
libs  <- lapply(.kv(getargs("--libs")),   readRDS)
fits  <- getargs("--fits")
say("collect: ", p$context, " -- ", length(fits), " fit(s), resolutions ",
    paste(names(truth), collapse = ", "))

pooled <- collect_benchmark(fits, truth, out_dir = ".", scoring = p$scoring,
                            abundance_kind = p$abundance_kind %||% list(),
                            libs = libs,
                            compartments = p$compartments, seed = p$scoring$seed %||% 43L)
# context column on the headline table, for the cross-context summary
if (!is.null(pooled))
  readr::write_csv(dplyr::mutate(pooled, context = p$context, .before = 1),
                   "metrics_pooled_with_context.csv")
say("collect done")
