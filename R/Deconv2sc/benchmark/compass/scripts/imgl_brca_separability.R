# Full-data cellGeometry signatures at each depth for iMGL (GSE226077, our
# clusters at resolution 0.2/0.4/0.8) and breast cancer (GSE176078, the
# authors' celltype_major/minor/subset), and the cosine similarity between
# states. Writes census_run/thesis/signatures/<ds>_<depth>.rds and
# census_run/results/thesis_cosine_summary.csv.
# Usage (R): W <- "<work folder>"; source("imgl_brca_separability.R")
suppressPackageStartupMessages({ library(Seurat); library(tidyverse); library(cellGeometry) })
DR <- file.path(W, "repos/Deconv2sc/R/Deconv2sc")
for (f in c("utils.R", "markers.R", "deconv.R")) source(file.path(DR, "R", f))
OUT <- file.path(W, "census_run/thesis/signatures"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
sets <- list(imgl = list(file = "data/imgl/imgl_seurat.rds", depths = c(depth1 = "depth1", depth2 = "depth2", depth3 = "depth3")),
             brca = list(file = "data/brca/brca_seurat.rds", depths = c(depth1 = "celltype_major", depth2 = "celltype_minor", depth3 = "celltype_subset")))
summ <- list(); cosl <- list()
for (ds in names(sets)) {
  so <- readRDS(file.path(W, sets[[ds]]$file))
  so <- DietSeurat(so, layers = "counts", assays = "RNA"); invisible(gc())
  for (d in names(sets[[ds]]$depths)) {
    f <- file.path(OUT, paste0(ds, "_", d, ".rds"))
    mk <- if (file.exists(f)) readRDS(f) else {
      # signatures are state means: at most 3000 cells per state, one core (forked workers ran out of memory)
      set.seed(1); lab <- sets[[ds]]$depths[[d]]
      keep <- so@meta.data |> rownames_to_column("cell") |> group_by(s = .data[[lab]]) |> slice_sample(n = 3000) |> pull(cell)
      m <- build_cell_markers(subset(so, cells = keep), label = lab, cores = 1); saveRDS(m, f); m }
    cs <- cos_similarity(mk); od <- cs[upper.tri(cs)]; dd <- cs; diag(dd) <- NA
    i <- which(dd == max(dd, na.rm = TRUE), arr.ind = TRUE)[1, ]
    cosl[[paste(ds, d)]] <- cs
    summ[[length(summ) + 1]] <- tibble(dataset = ds, depth = d, label = sets[[ds]]$depths[[d]], states = nrow(cs),
      genes = length(unique(unlist(mk$geneset))), median_cos = median(od), pairs_above_0.9 = sum(od > 0.9),
      share_above_0.9 = mean(od > 0.9), top_pair = paste(rownames(cs)[i[1]], "~", colnames(cs)[i[2]]), top_cos = dd[i[1], i[2]])
    cat(ds, d, "done\n")
  }
  rm(so); invisible(gc())
}
summ <- bind_rows(summ); write_csv(summ, file.path(W, "census_run/results/thesis_cosine_summary.csv"))
saveRDS(cosl, file.path(OUT, "cosine_matrices.rds"))
print(as.data.frame(summ |> mutate(across(where(is.double), ~ round(.x, 3)))))
