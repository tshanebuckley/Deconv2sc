# Ovarian cancer (GSE217517, Hippen et al. 2023): per tumour, single cells and
# three bulks (intact chunk ribo-depleted; dissociated cells ribo-depleted;
# dissociated cells poly-A). Major cell types labelled from marker genes on
# the merged clustering (hgsoc_sc_clustered.rds). Tumour 2428 (425 cells) left
# out. References: heldout (other 6 tumours) and own tumour (states >= 20
# cells), raw cellGeometry signature, at most 1,000 cells per state. COMPASS
# real-bulk settings + qqmap, fixed deconvolve(). Each bulk and the tumour's
# own pseudo-bulk fitted separately. Resumable.
# Usage (R): W <- "<work folder>"; source("run_hgsoc.R")
suppressPackageStartupMessages({ library(Seurat); library(tidyverse); library(Matrix); library(cellGeometry) })
REPO <- file.path(W, "repos/Deconv2sc"); B <- file.path(REPO, "R/Deconv2sc/benchmark/compass")
source(file.path(B, "scripts/census_benchmark.R")); source_pipeline(REPO); stopifnot(exists("sync_markers_to_bulk"))
method_opt <- yaml::read_yaml(file.path(B, "methods/compass.yml")); scoring <- yaml::read_yaml(file.path(B, "steps/scoring.yml"))
H <- file.path(W, "data/hgsoc"); HX <- file.path(W, ".cache/hgsoc-raw"); OUT <- file.path(W, "census_run/thesis/hgsoc"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
MAX_PER_STATE <- 1000; MIN_CELLS <- 20
lab <- c(`7` = "Epithelial", `14` = "Epithelial", `17` = "Epithelial", `18` = "Epithelial", `20` = "Epithelial",
         `3` = "Fibroblasts", `8` = "Fibroblasts", `15` = "Fibroblasts", `16` = "Fibroblasts", `9` = "Pericytes", `22` = "Pericytes",
         `12` = "Endothelial", `13` = "Endothelial", `0` = "T/NK", `1` = "T/NK", `2` = "T/NK", `11` = "T/NK", `19` = "T/NK",
         `4` = "Myeloid", `5` = "Myeloid", `21` = "B cells", `10` = "Plasma", `24` = "Plasma")
so <- readRDS(file.path(H, "hgsoc_sc_clustered.rds"))
so$celltype <- unname(lab[as.character(so$seurat_clusters)])
so <- subset(so, cells = colnames(so)[!is.na(so$celltype) & so$tumour != "2428"]); so <- DietSeurat(so, layers = "counts", assays = "RNA"); invisible(gc())
md <- so@meta.data; X <- LayerData(so, layer = "counts"); UNITS <- sort(unique(md$tumour))
truth <- md |> count(unit = tumour, state = celltype) |> group_by(unit) |> mutate(prop = n / sum(n)) |> ungroup()
write_csv(truth, file.path(OUT, "truth.csv"))
# bulks: STAR ReadsPerGene, reverse-stranded column; Ensembl -> symbol from the single-cell features file
feat <- read_tsv(list.files(HX, "single_cell_features_2251", full.names = TRUE), col_names = FALSE, show_col_types = FALSE)
sym <- setNames(make.unique(feat$X2), feat$X1)
read_bulk <- function(kind) sapply(UNITS, function(u) { f <- list.files(HX, paste0("bulk_", kind, "_", u, "_STAR"), full.names = TRUE)
  x <- read_tsv(f, col_names = FALSE, show_col_types = FALSE) |> filter(!startsWith(X1, "N_")); v <- setNames(x$X4, x$X1); v <- v[names(v) %in% names(sym)]; names(v) <- sym[names(v)]; v })
bulks <- list(chunk_ribo = read_bulk("chunk_ribo"), dissociated_ribo = read_bulk("dissociated_ribo"), dissociated_polyA = read_bulk("dissociated_polyA"))
dup <- function(m) if (ncol(m) == 1) cbind(m, `__dup` = m[, 1]) else m
refcells <- function(cells) md[cells, ] |> rownames_to_column("cell") |> group_by(state = celltype) |> filter(n() >= MIN_CELLS) |> slice_sample(n = MAX_PER_STATE) |> ungroup()
build <- function(cells, fd) { dir.create(fd, recursive = TRUE, showWarnings = FALSE); f <- file.path(fd, "markers_raw.rds"); if (file.exists(f)) return(f)
  saveRDS(build_cell_markers(subset(so, cells = cells), label = "celltype", cores = 1, verbose = FALSE), f); f }
fit_one <- function(target, mkf, fd, u, ref, kind) {
  dir.create(fd, recursive = TRUE, showWarnings = FALSE)
  ok <- tryCatch({ invisible(capture.output(run_compass_fit(dup(target), mkf, method_opt, "bulk", scoring, fd, resolution = "depth1"))); TRUE },
    error = function(e) { writeLines(conditionMessage(e), file.path(fd, "FAILED.txt")); FALSE })
  if (!ok) return(NULL)
  x <- as.matrix(read.csv(file.path(fd, "compass/cell_counts.csv"), row.names = 1, check.names = FALSE)); x <- x[!grepl("__dup$", rownames(x)), , drop = FALSE]
  tibble(state = colnames(x), est = as.numeric(x[1, ] / max(sum(x[1, ]), 1e-300)), unit = u, ref = ref, target = kind)
}
set.seed(1)
for (u in UNITS) {
  fu <- file.path(OUT, "fits", u); if (file.exists(file.path(fu, "est.csv"))) next
  uc <- rownames(md)[md$tumour == u]
  mks <- c(heldout = build(refcells(rownames(md)[md$tumour != u])$cell, file.path(fu, "heldout")), own = build(refcells(uc)$cell, file.path(fu, "own")))
  targets <- c(lapply(bulks, function(b) b[, u, drop = FALSE]), list(own_pseudobulk = matrix(Matrix::rowSums(X[, uc]), dimnames = list(rownames(X), u))))
  rows <- list()
  for (r in names(mks)) for (k in names(targets)) rows[[length(rows) + 1]] <- fit_one(targets[[k]], mks[[r]], file.path(fu, r, k), u, r, k)
  write_csv(bind_rows(rows), file.path(fu, "est.csv")); cat(format(Sys.time(), "%H:%M"), u, "done\n")
}
est <- list.files(file.path(OUT, "fits"), "^est.csv$", recursive = TRUE, full.names = TRUE) |> map_dfr(read_csv, show_col_types = FALSE)
write_csv(est, file.path(OUT, "estimates.csv"))
cat("failed fits:", length(list.files(file.path(OUT, "fits"), "FAILED.txt", recursive = TRUE)), "\n")
