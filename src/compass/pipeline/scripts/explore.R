#!/usr/bin/env Rscript
# explore.R -- value tables for writing a context's query block
#   Rscript explore.R --params params.json
# params: query (the context's block, possibly partial), cache_dir, columns, out
# Applies whatever filters the block already has, then counts cells per value
# of each listed column. Run it with an empty `include:` to see everything.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "_bootstrap.R"))
lib_source("04_query.R")

p <- PARAMS
tb <- explore_curated_atlas(p$query, cache_dir = p$cache_dir, columns = p$columns)
readr::write_tsv(tb, p$out)
for (col in unique(tb$column)) {
  cat("\n== ", col, "\n", sep = "")
  sub <- tb[tb$column == col, ]
  print(utils::head(as.data.frame(sub[, c("value", "n_cells")]), 40), row.names = FALSE)
}
say("wrote ", p$out)
