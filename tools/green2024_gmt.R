#!/usr/bin/env Rscript
# green2024_gmt.R -- DLPFC cell-state marker gene sets from Green et al. 2024
#   Rscript tools/green2024_gmt.R <Supplemental_Table2.xlsx> <out.gmt> [top_n = 50]
# Input: Supplementary Table 2 of Green et al., Nature 633:634-645 (2024),
# doi:10.1038/s41586-024-07871-6 (PubMed Central PMC11877878, file
# NIHMS2051794-supplement-Supplemental_Table2.xlsx). Its "DEGs" sheet lists, per
# cell type and state (e.g. Mic.12), the genes differential against the other
# states of that cell type (Seurat columns avg_log2FC, pct.1, pct.2, p_val_adj).
# One gene set per state: its upregulated genes (avg_log2FC > 0, p_val_adj < 0.05),
# the top_n by avg_log2FC; states with fewer than 5 such genes are dropped.
# Output: GMT, one line per state: GREEN2024_<state> <tab> <cell type> <tab> genes.
suppressPackageStartupMessages({library(dplyr); library(readxl)})
a <- commandArgs(trailingOnly = TRUE)
if (length(a) < 2) stop("usage: green2024_gmt.R <Supplemental_Table2.xlsx> <out.gmt> [top_n]")
top_n <- if (length(a) >= 3) as.integer(a[3]) else 50L
deg <- read_excel(a[1], sheet = "DEGs", guess_max = 1e5) |>
  select(cell_type = cell.type, state, gene, avg_log2FC, p_val_adj) |>
  mutate(across(c(avg_log2FC, p_val_adj), as.numeric)) |>
  filter(!is.na(gene), avg_log2FC > 0, p_val_adj < 0.05) |>
  distinct(state, gene, .keep_all = TRUE)
sets <- deg |> group_by(cell_type, state) |> slice_max(avg_log2FC, n = top_n, with_ties = FALSE) |>
  summarise(n = n(), genes = paste(gene, collapse = "\t"), .groups = "drop") |> filter(n >= 5)
writeLines(paste0("GREEN2024_", sets$state, "\t", sets$cell_type, "\t", sets$genes), a[2])
cat(nrow(sets), "gene sets written to", a[2], "\n")
print(sets |> group_by(cell_type) |> summarise(states = n(), min_genes = min(n), median_genes = median(n)), n = 30)
