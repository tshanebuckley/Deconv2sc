#!/usr/bin/env Rscript
# context_reference.R -- context-filtered ProjecTILs reference, one resolution
#   Rscript context_reference.R --params params.json --atlas merged.rds
# params: context, resolution, res_col, assay, atlas_filter, reference, gate
# writes: reference.rds  states.txt  lib_per_state.rds  reference_summary.tsv
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "_bootstrap.R"))
lib_source(c("01_atlas.R", "05_label_transfer.R"))

p <- PARAMS
say("context_reference: ", p$context, " / ", p$resolution)
atlas <- readRDS(getarg("--atlas"))
r <- build_context_reference(atlas, filters = p$atlas_filter, res_col = p$res_col,
                             opt = p$reference, gate = p$gate %||% list(enabled = TRUE),
                             assay = p$assay %||% "RNA")
rm(atlas); gc(verbose = FALSE)

saveRDS(r$ref, "reference.rds")
writeLines(r$states, "states.txt")
saveRDS(r$lib_per_state, "lib_per_state.rds")
write_tsv_out(dplyr::mutate(r$summary, context = p$context, resolution = p$resolution, .before = 1),
              "reference_summary.tsv")
say("context_reference done")
