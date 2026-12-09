#!/usr/bin/env Rscript
# compass_markers.R -- COMPASS signature from the merged atlas, one context x resolution
#   Rscript compass_markers.R --params params.json --atlas merged.rds [--states states.txt]
# --states: the context reference's state list. The signature is built on
#   exactly those states (the label column is added to the context filter), so
#   COMPASS never estimates a state that has no truth row.
# params: context, resolution, res_col, atlas_filter, markers, marker_pipeline
#         (override lists), deconv2sc_src, use_library, amplify (TRUE for real bulk)
# writes: markers_raw.rds  [markers_sm.rds  marker_pipeline.rds]  context_filters.yaml
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "_bootstrap.R"))
lib_source("14_compass.R")

p <- PARAMS
say("compass_markers: ", p$context, " / ", p$resolution,
    if (isTRUE(p$amplify)) " (+ signal amplification)" else "")
compass_load_deconv2sc(p$deconv2sc_src, use_library = p$use_library)

flt <- p$atlas_filter %||% list()
if (!is.null(getarg("--states"))) {
  st <- readLines(getarg("--states"))
  flt[[p$res_col]] <- st
  say("compass_markers: restricted to the reference's ", length(st), " states")
}
filters <- if (length(flt)) write_filters_yaml(flt, "context_filters.yaml") else NA
compass_markers_from_atlas(merged_rds = normalizePath(getarg("--atlas")), label_col = p$res_col,
                           filters_yaml = filters, markers = p$markers %||% list(),
                           pipeline = p$marker_pipeline %||% list(), out_dir = ".",
                           resolution = p$resolution, amplify = isTRUE(p$amplify))
say("compass_markers done")
