#!/usr/bin/env Rscript
# merge_atlas.R -- CD4 + CD8 TCellMap -> one shared reference (standalone step)
#   Rscript merge_atlas.R --params params.json
# params: inputs {lineage: path}, labels {res: {lineage: col}}, assay,
#         feature_join, sample_col, min_cells_per_state, summary_columns
# writes: merged.rds  metadata_summary.tsv  state_counts.tsv  genes.txt
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "_bootstrap.R"))
lib_source("01_atlas.R")

p <- PARAMS
lins <- names(p$inputs)
# labels arrive as res -> lineage -> column; merge_tcm_atlas wants lineage -> res -> column
label_map <- stats::setNames(lapply(lins, function(L)
  stats::setNames(lapply(names(p$labels), function(r) p$labels[[r]][[L]]), names(p$labels))), lins)

merged <- merge_tcm_atlas(inputs = p$inputs, out = "merged.rds", label_map = label_map,
                          assay = p$assay %||% "RNA",
                          feature_join = p$feature_join %||% "intersect",
                          sample_col = p$sample_col, min_cells = p$min_cells_per_state %||% 0L,
                          project = p$name %||% "tcm")

md <- merged@meta.data
res_cols <- paste0("resolution_", names(p$labels))
write_tsv_out(metadata_summary(md, p$summary_columns %||% character(0)), "metadata_summary.tsv")
# per-state counts by the summary columns, one block per resolution: what a
# context filter will leave for each state
sc <- dplyr::bind_rows(lapply(res_cols, function(rc)
  metadata_summary(md, setdiff(p$summary_columns %||% character(0), "batch"), rc) |>
    dplyr::rename(state = dplyr::all_of(rc)) |>
    dplyr::mutate(resolution = sub("^resolution_", "", rc), .before = 1)))
write_tsv_out(sc, "state_counts.tsv")
writeLines(rownames(merged), "genes.txt")
say("merge_atlas done")
