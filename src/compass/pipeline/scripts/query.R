#!/usr/bin/env Rscript
# query.R -- one context's query cells
#   Rscript query.R --params params.json [--file query_input.rds]
# params: context, query {source, include, like, exclude, prefilter_cell_types, sample_col}, cache_dir
#   source "curated_atlas": CuratedAtlasQueryR download (needs network on first use)
#   source "file":          a Seurat RDS of raw counts, passed as --file
# writes: query.rds  query_summary.tsv
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "_bootstrap.R"))
lib_source("04_query.R")

p <- PARAMS
src <- p$query$source %||% "curated_atlas"
say("query: ", p$context, " (source: ", src, ")")
out <- switch(src,
  curated_atlas = query_curated_atlas(p$query, cache_dir = p$cache_dir),
  file          = query_from_file(p$query, getarg("--file")),
  stop("query: unknown source '", src, "'")
)
saveRDS(out$object, "query.rds")
write_tsv_out(dplyr::mutate(out$summary, context = p$context, .before = 1), "query_summary.tsv")
say("query done")
