#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# tests/test_gate.R -- ProjecTILs label transfer with the gate ON and OFF
#
#   Rscript tests/test_gate.R <merged_atlas.rds> <query.rds> <sample_col> [scgate_db]
#
# Needs Seurat, ProjecTILs, STACAS, scGate (and internet for the scGate
# models unless gate.scgate_db is set). Builds a small context reference,
# projects the query both ways and checks the gate's effect:
#   gate ON   only cells scGate calls T cells can be labelled
#   gate OFF  every cell is projected (gate_pass all TRUE)
# ---------------------------------------------------------------------------
suppressPackageStartupMessages(library(testthat))
args <- commandArgs(trailingOnly = TRUE)
PIPE <- normalizePath(file.path("src", "compass", "pipeline"))
for (f in c("00_utils.R", "02_context.R", "05_label_transfer.R")) source(file.path(PIPE, "lib", f))

atlas <- readRDS(args[1])
query <- readRDS(args[2])
query$.sample <- as.character(query@meta.data[[args[3]]])
set.seed(1)
query <- subset(query, cells = sample(colnames(query), min(3000, ncol(query))))

opt <- list(reference = list(min_cells_per_state = 30, max_cells_per_state = 300,
                             integration = "none", nfeatures = 1500, ndim = 20,
                             recalculate_umap = FALSE, seed = 1),
            projection = list(split_by_sample = TRUE, k = 5, min_confidence = 0.2, ncores = 1),
            keep = list(min_confidence = 0.5))

for (on in c(TRUE, FALSE)) {
  gate <- list(enabled = on, scgate_model = c("human", "generic", "Tcell"),
               scgate_db = if (length(args) >= 4) args[4] else NULL)
  r <- build_context_reference(atlas, filters = list(TissueType = "Blood"),
                               res_col = "resolution_depth1", opt = opt$reference, gate = gate)
  lab <- project_query(query, r$ref, c(opt, list(gate = gate)))
  print(label_summary(lab))
  test_that(sprintf("gate %s", if (on) "ON filters non-T cells" else "OFF projects every cell"), {
    if (on) {
      expect_lt(sum(lab$gate_pass), nrow(lab))          # PBMC: B, NK, monocytes are gated out
      expect_true(all(is.na(lab$label[!lab$gate_pass])))
    } else {
      expect_true(all(lab$gate_pass))
      expect_gt(sum(!is.na(lab$label)), sum(lab$gate_pass) * 0.5)
    }
    expect_true(all(lab$label[!is.na(lab$label)] %in% r$states))
  })
}
cat("\ngate test done\n")
