#!/usr/bin/env Rscript
# simulation.R -- bulk + truth from a simulation record, one context x resolution
#   Rscript simulation.R --params params.json --files CD4=a.rds CD8=b.rds
# params: context, resolution, simulation {bulk_slot, truth_slot, merge}
# writes: bulk.rds  truth.rds  states.txt  lib_per_state.rds (NULL: no atlas
#         cells here)  bulk_summary.tsv  truth_spread.tsv
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "_bootstrap.R"))
lib_source(c("06_bulk.R", "07_simulation.R"))

p <- PARAMS
s <- p$simulation %||% list()
kv <- getargs("--files")
files <- stats::setNames(as.list(sub("^[^=]+=", "", kv)), sub("=.*$", "", kv))
say("simulation: ", p$context, " / ", p$resolution, " (", length(files), " compartment file(s))")

sim   <- load_simulation_files(files, s$bulk_slot %||% "sim_bulk", s$truth_slot %||% "sim_counts")
bulk  <- merge_sim_bulk(sim, how = s$merge %||% "sum")
truth <- merge_sim_truth(sim)
k <- intersect(colnames(bulk), colnames(truth))
if (length(k) < ncol(bulk)) say("simulation: ", ncol(bulk) - length(k), " bulk sample(s) without truth dropped")
bulk <- bulk[, k, drop = FALSE]; truth <- truth[, k, drop = FALSE]

saveRDS(bulk, "bulk.rds")
saveRDS(truth, "truth.rds")
writeLines(rownames(truth), "states.txt")
saveRDS(NULL, "lib_per_state.rds")
tag <- function(d) dplyr::mutate(d, context = p$context, resolution = p$resolution, .before = 1)
write_tsv_out(tag(tibble::tibble(sample = colnames(bulk), kind = "simulation",
                                 library_size = colSums(bulk),
                                 n_states_present = colSums(truth > 0))), "bulk_summary.tsv")
write_tsv_out(tag(truth_spread(truth)), "truth_spread.tsv")
say("simulation done")
