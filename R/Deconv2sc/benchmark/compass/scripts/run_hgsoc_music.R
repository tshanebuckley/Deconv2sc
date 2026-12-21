# MuSiC on the same ovarian design as run_hgsoc.R: 7 tumours, references
# heldout (other 6 tumours, subjects = tumours) and own (that tumour's cells,
# split at random into 3 pseudo-subjects because MuSiC needs >= 2 subjects to
# estimate cross-subject variance), states >= 20 cells, at most 1,000 cells per
# state; inputs = the three bulks and the tumour's own pseudo-bulk. Output is
# MuSiC's weighted cell-type proportions (Est.prop.weighted, cell scale) in est, and its
# unweighted NNLS estimate (Est.prop.allgene, all genes equally weighted) in est_allgene.
# Usage (R): W <- "<work folder>"; source("run_hgsoc_music.R")
suppressPackageStartupMessages({ library(Seurat); library(tidyverse); library(Matrix); library(MuSiC); library(SingleCellExperiment) })
H <- file.path(W, "data/hgsoc"); HX <- file.path(W, ".cache/hgsoc-raw"); OUT <- file.path(W, "census_run/thesis/hgsoc_music"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
MAX_PER_STATE <- 1000; MIN_CELLS <- 20
lab <- c(`7` = "Epithelial", `14` = "Epithelial", `17` = "Epithelial", `18` = "Epithelial", `20` = "Epithelial",
         `3` = "Fibroblasts", `8` = "Fibroblasts", `15` = "Fibroblasts", `16` = "Fibroblasts", `9` = "Pericytes", `22` = "Pericytes",
         `12` = "Endothelial", `13` = "Endothelial", `0` = "T/NK", `1` = "T/NK", `2` = "T/NK", `11` = "T/NK", `19` = "T/NK",
         `4` = "Myeloid", `5` = "Myeloid", `21` = "B cells", `10` = "Plasma", `24` = "Plasma")
so <- readRDS(file.path(H, "hgsoc_sc_clustered.rds")); so$celltype <- unname(lab[as.character(so$seurat_clusters)])
so <- subset(so, cells = colnames(so)[!is.na(so$celltype) & so$tumour != "2428"]); so <- DietSeurat(so, layers = "counts", assays = "RNA"); invisible(gc())
md <- so@meta.data; X <- LayerData(so, layer = "counts"); UNITS <- sort(unique(md$tumour))
feat <- read_tsv(list.files(HX, "single_cell_features_2251", full.names = TRUE), col_names = FALSE, show_col_types = FALSE)
sym <- setNames(make.unique(feat$X2), feat$X1)
read_bulk <- function(kind) sapply(UNITS, function(u) { f <- list.files(HX, paste0("bulk_", kind, "_", u, "_STAR"), full.names = TRUE)
  x <- read_tsv(f, col_names = FALSE, show_col_types = FALSE) |> filter(!startsWith(X1, "N_")); v <- setNames(x$X4, x$X1); v <- v[names(v) %in% names(sym)]; names(v) <- sym[names(v)]; v })
bulks <- list(chunk_ribo = read_bulk("chunk_ribo"), dissociated_ribo = read_bulk("dissociated_ribo"), dissociated_polyA = read_bulk("dissociated_polyA"))
refcells <- function(cells) md[cells, ] |> rownames_to_column("cell") |> group_by(state = celltype) |> filter(n() >= MIN_CELLS) |> slice_sample(n = MAX_PER_STATE) |> ungroup()
mk_sce <- function(rc, subj) SingleCellExperiment(assays = list(counts = X[, rc$cell]), colData = DataFrame(celltype = rc$state, subject = subj))
run_music <- function(target, sce) {
  g <- intersect(rownames(target), rownames(sce)); tg <- target[g, , drop = FALSE]
  if (ncol(tg) == 1) tg <- cbind(tg, `__dup` = tg[, 1])
  r <- music_prop(bulk.mtx = tg, sc.sce = sce[g, ], clusters = "celltype", samples = "subject", verbose = FALSE)
  p <- r$Est.prop.weighted[1, ]; a <- r$Est.prop.allgene[1, names(p)]; tibble(state = names(p), est = as.numeric(p), est_allgene = as.numeric(a))
}
set.seed(1); rows <- list()
for (u in UNITS) {
  uc <- rownames(md)[md$tumour == u]
  rh <- refcells(rownames(md)[md$tumour != u]); ro <- refcells(uc)
  refs <- list(heldout = mk_sce(rh, md[rh$cell, "tumour"]), own = mk_sce(ro, paste0("ps", sample(1:3, nrow(ro), replace = TRUE))))
  targets <- c(lapply(bulks, function(b) b[, u, drop = FALSE]), list(own_pseudobulk = matrix(Matrix::rowSums(X[, uc]), dimnames = list(rownames(X), u))))
  for (r in names(refs)) for (k in names(targets)) {
    e <- tryCatch(run_music(targets[[k]], refs[[r]]), error = function(e) { message(u, " ", r, " ", k, ": ", conditionMessage(e)); NULL })
    if (!is.null(e)) rows[[length(rows) + 1]] <- e |> mutate(unit = u, ref = r, target = k)
  }
  cat(format(Sys.time(), "%H:%M"), u, "done\n")
}
est <- bind_rows(rows); write_csv(est, file.path(OUT, "estimates.csv")); cat("fits:", nrow(distinct(est, unit, ref, target)), "of", length(UNITS) * 8, "\n")
