# MuSiC on the same designs that cellGeometry was scored on.
#   imgl  (run_thesis_heldout.R): leave-one-condition-out over 10 conditions,
#         depths 1-3; reference = cells of the other 9 conditions (MuSiC
#         subjects = conditions); targets = each TPM bulk replicate of the
#         held-out condition and that condition's own pseudo-bulk.
#   brca14 (run_brca14.R): 14 verified tumours, label sets depth1/ptil/depth2/
#         depth3, references heldout (subjects = the other 13 tumours), full
#         (all 14) and own (the tumour's cells split at random into 3
#         pseudo-subjects, since MuSiC needs >= 2); targets = real bulk and own
#         pseudo-bulk. States < 20 cells left out of every reference, as before.
# At most 1,000 cells per state. Bulk and pseudo-bulk are fitted together on the
# genes shared by bulk and single cells. Saves MuSiC's weighted estimate (est)
# and its unweighted all-gene NNLS estimate (est_allgene), both cell proportions.
# Resumable per unit. Usage (R): W <- "<work folder>"; DS <- "imgl"; source("run_music_thesis.R")
suppressPackageStartupMessages({ library(Seurat); library(tidyverse); library(Matrix); library(MuSiC); library(SingleCellExperiment) })
MAX_PER_STATE <- 1000; MIN_CELLS <- 20
OUT <- file.path(W, "census_run/thesis/music", DS); dir.create(file.path(OUT, "units"), recursive = TRUE, showWarnings = FALSE)
if (DS == "imgl") {
  so <- readRDS(file.path(W, "data/imgl/imgl_seurat.rds")); UNITCOL <- "condition"
  LS <- c(depth1 = "depth1", depth2 = "depth2", depth3 = "depth3"); REFS <- "heldout"
  bulk <- as.matrix(read.delim(file.path(W, "data/imgl/imgl_bulk_tpm.tsv"), row.names = 1, check.names = FALSE))
  bunit <- sub("_rep[0-9]+$", "", colnames(bulk))
} else {
  pair <- read_csv(file.path(W, "census_run/results/brca_bulk_sc_pairing_check.csv"), show_col_types = FALSE)
  U14 <- pair$tumour[pair$rank_of_own == 1]; stopifnot(length(U14) == 14)
  so <- readRDS(file.path(W, "data/brca/brca_seurat.rds")); so <- subset(so, cells = colnames(so)[so$patient %in% U14]); UNITCOL <- "patient"
  pj <- read_tsv(file.path(W, "census_run/thesis/brca_projectils/labels.tsv"), show_col_types = FALSE) |> filter(kept)
  so$ptil <- ifelse(so$celltype_major == "T-cells", pj$label[match(colnames(so), pj$cell)], so$celltype_major)
  LS <- c(depth1 = "celltype_major", ptil = "ptil", depth2 = "celltype_minor", depth3 = "celltype_subset"); REFS <- c("heldout", "full", "own")
  bulk <- as.matrix(read.delim(file.path(W, "data/brca/brca_bulk_counts.tsv"), row.names = 1, check.names = FALSE))[, U14]
  bunit <- colnames(bulk)
}
so <- DietSeurat(so, layers = "counts", assays = "RNA"); invisible(gc())
md <- so@meta.data; X <- LayerData(so, layer = "counts"); rm(so); invisible(gc())
UNITS <- intersect(unique(bunit), unique(md[[UNITCOL]]))
G <- intersect(rownames(bulk), rownames(X)); cat(DS, ": units", length(UNITS), "; shared genes", length(G), "\n")
refcells <- function(pool, lab) md[pool, ] |> rownames_to_column("cell") |> filter(!is.na(.data[[lab]])) |>
  group_by(state = .data[[lab]]) |> filter(n() >= MIN_CELLS) |> slice_sample(n = MAX_PER_STATE) |> ungroup()
fit <- function(tg, rc, subj) {
  sce <- SingleCellExperiment(assays = list(counts = X[G, rc$cell]), colData = DataFrame(celltype = rc$state, subject = subj))
  r <- music_prop(bulk.mtx = tg, sc.sce = sce, clusters = "celltype", samples = "subject", verbose = FALSE)
  w <- r$Est.prop.weighted; a <- r$Est.prop.allgene[rownames(w), colnames(w), drop = FALSE]
  tibble(sample = rep(rownames(w), ncol(w)), state = rep(colnames(w), each = nrow(w)), est = as.vector(w), est_allgene = as.vector(a))
}
set.seed(1)
for (u in UNITS) {
  fu <- file.path(OUT, "units", paste0(u, ".csv")); if (file.exists(fu)) next
  rows <- list()
  for (d in names(LS)) {
    lab <- LS[[d]]; uc <- rownames(md)[md[[UNITCOL]] == u & !is.na(md[[lab]])]
    tg <- cbind(bulk[G, bunit == u, drop = FALSE], pseudobulk = as.numeric(Matrix::rowSums(X[G, uc, drop = FALSE])))
    for (r in REFS) {
      rc <- switch(r, heldout = refcells(rownames(md)[md[[UNITCOL]] != u], lab), full = refcells(rownames(md), lab), own = refcells(uc, lab))
      if (n_distinct(rc$state) < 2) next
      subj <- if (r == "own") paste0("ps", sample(1:3, nrow(rc), replace = TRUE)) else md[rc$cell, UNITCOL]
      e <- tryCatch(fit(tg, rc, subj), error = function(e) { message(u, " ", d, " ", r, ": ", conditionMessage(e)); NULL })
      if (!is.null(e)) rows[[length(rows) + 1]] <- e |> mutate(unit = u, ls = d, ref = r, target = ifelse(sample == "pseudobulk", "pseudobulk", "bulk"))
    }
  }
  write_csv(bind_rows(rows), fu); cat(format(Sys.time(), "%H:%M"), DS, u, "done\n")
}
est <- list.files(file.path(OUT, "units"), full.names = TRUE) |> map_dfr(read_csv, show_col_types = FALSE, col_types = cols(unit = "c"))
write_csv(est, file.path(OUT, "estimates.csv")); cat(DS, "fits:", nrow(distinct(est, unit, ls, ref, sample)), "\n")
