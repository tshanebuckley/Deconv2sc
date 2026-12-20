# Project the breast cancer (GSE176078) T cells onto the context-filtered BRCA
# tumour TCM reference with ProjecTILs, at TCM depth1 (the 24 CD4/CD8 states
# of the TCM signature used for the breast bulk), and tabulate per-tumour truth.
# Usage (R): W <- "<work folder>"; source("run_brca_projectils.R")
# Writes census_run/thesis/brca_projectils/{labels.tsv, reference_summary.tsv,
# truth_counts.csv} and census_run/results/brca_tcell_projectils_truth.csv.
suppressPackageStartupMessages({ library(Seurat); library(tidyverse) })
REPO <- file.path(W, "repos/Deconv2sc"); B <- file.path(REPO, "R/Deconv2sc/benchmark/compass")
source(file.path(B, "scripts/census_benchmark.R")); source_pipeline(REPO)
lt_opt <- yaml::read_yaml(file.path(B, "steps/label_transfer.yml"))
lt_opt$gate$scgate_db <- file.path(W, "scgate_db"); lt_opt$projection$ncores <- 1
lt_opt$reference$min_cells_per_state <- 1              # as the large BRCA run, so all 24 states anchor labels
OUT <- file.path(W, "census_run/thesis/brca_projectils"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
# reference: TCM, BRCA primary/metastatic tumour tissue
full <- readRDS("/home/tsb/claude-science/data/tcm/merged/merged.rds")
atlas <- subset(full, cells = colnames(full)[full$CancerType == "BRCA" & full$TissueType %in% TUMOUR_TISSUE]); rm(full); invisible(gc())
cat("TCM BRCA tumour cells:", ncol(atlas), "\n")
ctx <- build_context_reference(atlas, context_filter("BRCA"), "resolution_depth1", lt_opt$reference, gate = lt_opt$gate)
rm(atlas); invisible(gc())
write_tsv(ctx$summary, file.path(OUT, "reference_summary.tsv"))
# query: the authors' T cells (scGate gates again inside project_query)
br <- readRDS(file.path(W, "data/brca/brca_seurat.rds"))
q <- subset(br, cells = colnames(br)[br$celltype_major == "T-cells"]); rm(br); invisible(gc())
q$.sample <- as.character(q$patient)
cat("query T cells:", ncol(q), "in", n_distinct(q$.sample), "tumours\n")
lab <- project_query(q, ctx$ref, lt_opt) |>
  mutate(patient = q$patient[match(cell, colnames(q))], minor = q$celltype_minor[match(cell, colnames(q))])
write_tsv(lab, file.path(OUT, "labels.tsv"))
tc <- lab |> filter(kept) |> count(patient, state = label) |> complete(patient, state = ctx$states, fill = list(n = 0))
write_csv(tc, file.path(OUT, "truth_counts.csv"))
write_csv(tc |> group_by(patient) |> mutate(share = n / sum(n)) |> ungroup(), file.path(W, "census_run/results/brca_tcell_projectils_truth.csv"))
cat("kept", sum(lab$kept), "of", nrow(lab), "| gate pass", sum(lab$gate_pass), "\n")
print(lab |> count(minor, cd = substr(label, 1, 3), kept) |> as.data.frame())
