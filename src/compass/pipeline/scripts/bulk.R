#!/usr/bin/env Rscript
# bulk.R -- the bulk a context is deconvolved on, plus its truth
#   Rscript bulk.R --params params.json --query query.rds --labels labels.tsv.gz
#                  --states states.txt [--genes genes.txt] [--bulk real_bulk_file]
# params: context, resolution, bulk_kind ("pseudobulk" | "bulk"),
#         pseudobulk (steps/pseudobulk.yml + context overrides),
#         bulk {sample_map, strip_prefix}   (real bulk only)
# writes: bulk.rds  truth.rds  bulk_summary.tsv  truth_spread.tsv
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "_bootstrap.R"))
lib_source("06_bulk.R")

p <- PARAMS
say("bulk: ", p$context, " / ", p$resolution, " (", p$bulk_kind, ")")
labels <- readr::read_tsv(getarg("--labels"), show_col_types = FALSE)
states <- readLines(getarg("--states"))
genes  <- if (!is.null(getarg("--genes"))) readLines(getarg("--genes")) else NULL

out <- if (identical(p$bulk_kind, "bulk")) {
  b <- read_bulk_counts(getarg("--bulk"), strip_prefix = p$bulk$strip_prefix)
  real_bulk_truth(b, labels, states, p$pseudobulk, sample_map = p$bulk$sample_map,
                  atlas_genes = genes)
} else {
  suppressPackageStartupMessages(library(cellGeometry))
  query <- readRDS(getarg("--query"))
  make_pseudobulk(get_counts(query, "RNA"), labels, states, p$pseudobulk, atlas_genes = genes)
}
saveRDS(out$bulk, "bulk.rds")
saveRDS(out$truth, "truth.rds")
tag <- function(d) dplyr::mutate(d, context = p$context, resolution = p$resolution, .before = 1)
write_tsv_out(tag(out$summary), "bulk_summary.tsv")
write_tsv_out(tag(truth_spread(out$truth)), "truth_spread.tsv")
say("bulk done")
