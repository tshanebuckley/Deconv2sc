# Breast cancer, the 14 tumours whose bulk best matches their own single cells
# (census_run/results/brca_bulk_sc_pairing_check.csv). For each tumour, three
# references: heldout (cells of the other 13), full (all 14, own included) and
# own (that tumour's cells only; states < MIN_OWN cells left out), each at four
# label sets: depth1/2/3 = authors' major/minor/subset, ptil = major types with
# T cells split into their ProjecTILs TCM states (confidence >= 0.5; other T
# cells dropped). Variants: raw cellGeometry signature and the default Otsu
# marker_pipeline(). Each tumour's real bulk and its own pseudo-bulk (summed
# counts of its cells in that label set) are fitted with COMPASS real-bulk
# settings + qqmap and the fixed deconvolve(). Resumable.
# Usage (R): W <- "<work folder>"; source("run_brca14.R")
suppressPackageStartupMessages({ library(Seurat); library(tidyverse); library(Matrix); library(cellGeometry) })
REPO <- file.path(W, "repos/Deconv2sc"); B <- file.path(REPO, "R/Deconv2sc/benchmark/compass"); DR <- file.path(REPO, "R/Deconv2sc")
source(file.path(B, "scripts/census_benchmark.R")); source_pipeline(REPO); source(file.path(DR, "R/markers.R"))
stopifnot(exists("sync_markers_to_bulk"))
MAX_PER_STATE <- 1000; MIN_OWN <- 20
method_opt <- yaml::read_yaml(file.path(B, "methods/compass.yml")); stopifnot(method_opt$deconvolve$convert_bulk == "qqmap")
scoring <- yaml::read_yaml(file.path(B, "steps/scoring.yml"))
OUT <- file.path(W, "census_run/thesis/brca14"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
pair <- read_csv(file.path(W, "census_run/results/brca_bulk_sc_pairing_check.csv"), show_col_types = FALSE)
UNITS <- pair$tumour[pair$rank_of_own == 1]; stopifnot(length(UNITS) == 14)
so <- readRDS(file.path(W, "data/brca/brca_seurat.rds")); so <- DietSeurat(so, layers = "counts", assays = "RNA")
so <- subset(so, cells = colnames(so)[so$patient %in% UNITS]); invisible(gc())
pj <- read_tsv(file.path(W, "census_run/thesis/brca_projectils/labels.tsv"), show_col_types = FALSE) |> filter(kept)
so$ptil <- ifelse(so$celltype_major == "T-cells", pj$label[match(colnames(so), pj$cell)], so$celltype_major)
LS <- c(depth1 = "celltype_major", depth2 = "celltype_minor", depth3 = "celltype_subset", ptil = "ptil")
md <- so@meta.data; X <- LayerData(so, layer = "counts")
bulk <- as.matrix(read.delim(file.path(W, "data/brca/brca_bulk_counts.tsv"), row.names = 1, check.names = FALSE))[, UNITS]
truth <- imap_dfr(LS, function(lab, d) md |> filter(!is.na(.data[[lab]])) |> count(unit = patient, state = .data[[lab]]) |>
  group_by(unit) |> mutate(prop = n / sum(n)) |> ungroup() |> mutate(ls = d))
write_csv(truth, file.path(OUT, "truth.csv"))
dup <- function(m) if (ncol(m) == 1) cbind(m, `__dup` = m[, 1]) else m
build <- function(cells, lab, fd) {
  dir.create(fd, recursive = TRUE, showWarnings = FALSE)
  f <- file.path(fd, "markers_raw.rds"); if (file.exists(f)) return(readRDS(f))
  mk <- build_cell_markers(subset(so, cells = cells), label = lab, cores = 1, verbose = FALSE); saveRDS(mk, f); mk
}
fit_one <- function(target, mkf, d, fd, u, ref, v, kind) {
  dir.create(fd, recursive = TRUE, showWarnings = FALSE)
  ok <- tryCatch({ invisible(capture.output(run_compass_fit(dup(target), mkf, method_opt, "bulk", scoring, fd, resolution = d))); TRUE },
    error = function(e) { writeLines(conditionMessage(e), file.path(fd, "FAILED.txt")); FALSE })
  if (!ok) return(NULL)
  x <- as.matrix(read.csv(file.path(fd, "compass/cell_counts.csv"), row.names = 1, check.names = FALSE))
  x <- x[!grepl("__dup$", rownames(x)), , drop = FALSE]
  tibble(state = colnames(x), est = as.numeric(x[1, ] / max(sum(x[1, ]), 1e-300)), unit = u, ref = ref, ls = d, variant = v, target = kind)
}
set.seed(1)
refcells <- function(pool, lab) md[pool, ] |> rownames_to_column("cell") |> filter(!is.na(.data[[lab]])) |>
  group_by(state = .data[[lab]]) |> filter(n() >= MIN_OWN) |> slice_sample(n = MAX_PER_STATE) |> ungroup()   # states under MIN_OWN cells left out of every reference
# full references: one per label set
full_dir <- file.path(OUT, "full"); full_sig <- list()
for (d in names(LS)) {
  fd <- file.path(full_dir, d); dir.create(fd, recursive = TRUE, showWarnings = FALSE)
  full_sig[[d]] <- build(refcells(rownames(md), LS[[d]])$cell, LS[[d]], fd)
}
# label sets outer, finest last: depth3 fits take about an hour per tumour
for (d in c("depth1", "ptil", "depth2", "depth3")) {
  for (u in UNITS) {
  ucells <- rownames(md)[md$patient == u]
    lab <- LS[[d]]; fu <- file.path(OUT, "fits", u, d)
    if (file.exists(file.path(fu, "est.csv"))) next
    dir.create(fu, recursive = TRUE, showWarnings = FALSE)
    lc <- ucells[!is.na(md[ucells, lab])]
    pbk <- matrix(Matrix::rowSums(X[, lc, drop = FALSE]), dimnames = list(rownames(X), u))
    own_ok <- names(which(table(md[lc, lab]) >= MIN_OWN))
    mks <- list(
      heldout = build(refcells(rownames(md)[md$patient != u], lab)$cell, lab, file.path(fu, "heldout")),
      full = full_sig[[d]],
      own = if (length(own_ok) >= 2) build(lc[md[lc, lab] %in% own_ok], lab, file.path(fu, "own")) else NULL)
    rows <- list(); info <- list()
    for (r in names(mks)) { mk <- mks[[r]]; if (is.null(mk)) next
      rd <- file.path(fu, r); dir.create(rd, showWarnings = FALSE)
      op <- tryCatch(marker_pipeline(mk), error = function(e) NULL)
      sigs <- list(raw = mk); if (!is.null(op)) sigs$otsu <- op$mk_deconv
      info[[r]] <- tibble(unit = u, ls = d, ref = r, n_states = length(levels(factor(mk$subclass_table |> names()))),
        n_states2 = ncol(mk$genemeans), otsu_ok = !is.null(op), otsu_dropped = if (is.null(op)) NA else paste(op$dropped, collapse = ";"),
        genes_raw = length(unique(unlist(mk$geneset))), genes_otsu = if (is.null(op)) NA else length(unique(unlist(op$markers))))
      for (v in names(sigs)) {
        mkf <- file.path(rd, paste0("sig_", v, ".rds")); saveRDS(sigs[[v]], mkf)
        rows[[length(rows) + 1]] <- fit_one(bulk[, u, drop = FALSE], mkf, d, file.path(rd, v, "bulk"), u, r, v, "bulk")
        rows[[length(rows) + 1]] <- fit_one(pbk, mkf, d, file.path(rd, v, "pseudobulk"), u, r, v, "pseudobulk")
      }
    }
    write_csv(bind_rows(info), file.path(fu, "info.csv")); write_csv(bind_rows(rows), file.path(fu, "est.csv"))
    cat(format(Sys.time(), "%H:%M"), u, d, "done\n")
  }
}
est <- list.files(file.path(OUT, "fits"), "^est.csv$", recursive = TRUE, full.names = TRUE) |> map_dfr(read_csv, show_col_types = FALSE)
info <- list.files(file.path(OUT, "fits"), "^info.csv$", recursive = TRUE, full.names = TRUE) |> map_dfr(read_csv, show_col_types = FALSE)
write_csv(est, file.path(OUT, "estimates.csv")); write_csv(info, file.path(OUT, "signature_info.csv"))
fails <- list.files(file.path(OUT, "fits"), "FAILED.txt", recursive = TRUE)
cat("estimates:", nrow(est), "rows; failed fits:", length(fails), "\n"); if (length(fails)) print(fails)
