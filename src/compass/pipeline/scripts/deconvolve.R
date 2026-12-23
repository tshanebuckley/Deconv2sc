#!/usr/bin/env Rscript
# deconvolve.R -- one method on one pseudo-bulk
#   Rscript deconvolve.R --params params.json --bulk bulk.rds [--markers markers.rds]
# params: context, resolution, method, variant, bulk_kind, method_config, scoring, deconv2sc_src
# writes: fit.rds   (the same fit contract run_benchmark.R uses)
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "_bootstrap.R"))
lib_source(c("14_compass.R", "22_coverage.R"))

p <- PARAMS
variant <- p$variant %||% p$method
say("deconvolve: ", variant, " | ", p$context, " / ", p$resolution, " (", p$bulk_kind, ")")
bulk <- readRDS(getarg("--bulk"))

fit <- switch(p$method,
  COMPASS = {
    compass_load_deconv2sc(p$deconv2sc_src, use_library = p$method_config$use_library)
    run_compass_fit(bulk,
      markers_rds = normalizePath(getarg("--markers")),
      opt = p$method_config,
      bulk_type = if (identical(p$bulk_kind, "bulk")) "real" else "pseudo",
      scoring = p$scoring, work_dir = ".", resolution = p$resolution,
      variant = variant
    )
  },
  stop(
    "deconvolve: method '", p$method, "' is not wired into the pipeline yet ",
    "(planned through omnideconv)"
  )
)

fit$context <- p$context
saveRDS(fit, "fit.rds")
say(sprintf("deconvolve: %s done in %.1f s", variant, fit$runtime))
