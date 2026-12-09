#!/usr/bin/env Rscript
# label_transfer.R -- project query cells onto the context reference
#   Rscript label_transfer.R --params params.json --query query.rds --reference reference.rds
# params: context, resolution, label_transfer (steps/label_transfer.yml)
# writes: labels.tsv.gz  label_summary.tsv
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "_bootstrap.R"))
lib_source("05_label_transfer.R")

p <- PARAMS
say("label_transfer: ", p$context, " / ", p$resolution)
query <- readRDS(getarg("--query"))
ref   <- readRDS(getarg("--reference"))
lab   <- project_query(query, ref, p$label_transfer)

readr::write_tsv(lab, "labels.tsv.gz")
write_tsv_out(dplyr::mutate(label_summary(lab), context = p$context,
                            resolution = p$resolution, .before = 1), "label_summary.tsv")
say("label_transfer done")
