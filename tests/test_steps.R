#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# tests/test_steps.R -- the pipeline's own R logic on synthetic data
#
#   Rscript tests/test_steps.R          (from the repository root)
#
# Needs Seurat + tidyverse only. Covers what can be checked without the real
# atlas or the heavy packages: the atlas merge, context filters, pseudo-bulk
# and truth arithmetic, and the collect step (tables + figures). ProjecTILs,
# CuratedAtlasQueryR and cellGeometry are exercised only on the cluster.
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({ library(Seurat); library(testthat) })
PIPE <- normalizePath(file.path("src", "compass", "pipeline"))
for (f in c("00_utils.R", "01_atlas.R", "02_context.R", "06_bulk.R",
            "21_metrics.R", "22_coverage.R", "30_figures.R", "31_collect.R"))
  source(file.path(PIPE, "lib", f))
set.seed(1)
tmp <- tempfile("compass_test_"); dir.create(tmp)

# ---- synthetic lineage objects --------------------------------------------
fake_lineage <- function(lineage, states, genes, n = 60, cancer = c("SKCM", "LUAD")) {
  m <- Matrix::rsparsematrix(length(genes), n, density = 0.3,
                             rand.x = function(k) rpois(k, 3) + 1)
  dimnames(m) <- list(genes, sprintf("AAAC%04d-1", seq_len(n)))   # barcodes collide across lineages
  md <- data.frame(depth1_label = sample(paste0(lineage, "_", states), n, TRUE),
                   CancerType = sample(cancer, n, TRUE),
                   TissueType = sample(c("Tumor", "Blood"), n, TRUE),
                   batch = sample(c("studyA", "studyB"), n, TRUE),
                   row.names = colnames(m))
  CreateSeuratObject(counts = m, meta.data = md)
}
g_all <- sprintf("G%03d", 1:120)
cd4 <- fake_lineage("CD4", c("c0_Tcm", "c1_Treg"), g_all[1:110])
cd8 <- fake_lineage("CD8", c("c0_Tem", "c1_Tex", "c2_rare"), g_all[11:120])
f4 <- file.path(tmp, "CD4.rds"); f8 <- file.path(tmp, "CD8.rds")
saveRDS(cd4, f4); saveRDS(cd8, f8)

test_that("merge_tcm_atlas intersects features, keeps cells distinct, harmonises labels", {
  m <- merge_tcm_atlas(inputs = list(CD4 = f4, CD8 = f8), out = file.path(tmp, "merged.rds"),
                       label_map = list(CD4 = list(depth1 = "depth1_label"),
                                        CD8 = list(depth1 = "depth1_label")),
                       sample_col = "batch", min_cells = 15)
  expect_equal(nrow(m), 100)                         # G011..G110 shared
  expect_equal(ncol(m), 120)                         # no barcode collapsed
  expect_true(all(c("lineage", "resolution_depth1", "resolution_depth1_keep") %in% colnames(m@meta.data)))
  expect_setequal(unique(m$lineage), c("CD4", "CD8"))
  expect_true(all(startsWith(colnames(m)[m$lineage == "CD8"], "CD8_")))
  tb <- table(m$resolution_depth1)
  expect_identical(names(tb)[tb < 15], unique(m$resolution_depth1[!m$resolution_depth1_keep]))
  expect_true(file.exists(file.path(tmp, "merged.rds")))
})

test_that("filter_by_values ANDs columns and fails loudly", {
  md <- readRDS(file.path(tmp, "merged.rds"))@meta.data
  k <- filter_by_values(md, list(CancerType = "SKCM", TissueType = list("Tumor")))
  expect_equal(sum(k), sum(md$CancerType == "SKCM" & md$TissueType == "Tumor"))
  expect_error(filter_by_values(md, list(Cancer = "SKCM")), "not in metadata")
  expect_error(filter_by_values(md, list(CancerType = "BRCA")), "keep no cells")
  expect_true(all(filter_by_values(md, list())))
})

test_that("write_filters_yaml round-trips as column -> list of values", {
  p <- write_filters_yaml(list(CancerType = c("SKCM"), TissueType = c("Tumor", "Metastasis")),
                          file.path(tmp, "f.yaml"))
  y <- yaml::read_yaml(p)
  expect_equal(unlist(y$TissueType), c("Tumor", "Metastasis"))
  expect_equal(unlist(y$CancerType), "SKCM")
})

# ---- pseudo-bulk ----------------------------------------------------------
states <- c("CD4_c0_Tcm", "CD4_c1_Treg", "CD8_c0_Tem", "CD8_c1_Tex")
nq <- 900
qc <- Matrix::rsparsematrix(150, nq, 0.2, rand.x = function(k) rpois(k, 2) + 1)
dimnames(qc) <- list(c(g_all, sprintf("Q%02d", 1:30)), sprintf("q%04d", 1:nq))
labels <- tibble::tibble(cell = colnames(qc),
                         sample = sample(c("S1", "S2", "S3", "tiny"), nq, TRUE, prob = c(.33, .33, .32, .02)),
                         label = sample(c(states[1:3], NA), nq, TRUE),     # CD8_c1_Tex never observed
                         conf = runif(nq), gate_pass = runif(nq) > 0.1)
labels$kept <- labels$gate_pass & !is.na(labels$label) & labels$conf >= 0.3

test_that("make_pseudobulk (observed) uses each sample's own cells via simulate_bulk", {
  skip_if_not_installed("cellGeometry")
  pb <- make_pseudobulk(qc, labels, states,
                        opt = list(scope = "tcells", min_cells_per_sample = 50,
                                   restrict_to_atlas_genes = FALSE,
                                   simulate = list(samples = "observed", times = 1, seed = 7)))
  expect_setequal(colnames(pb$bulk), c("S1", "S2", "S3"))       # 'tiny' dropped
  expect_equal(unname(colSums(pb$truth)), rep(1, 3))
  expect_identical(rownames(pb$truth), states)                   # all states, in order
  expect_true(all(pb$truth["CD8_c1_Tex", ] == 0))               # unobserved state kept as zero
  k1 <- labels$kept & labels$sample == "S1"
  expect_equal(pb$truth["CD4_c0_Tcm", "S1"],
               sum(k1 & labels$label %in% "CD4_c0_Tcm") / sum(k1))   # truth = real composition
  # every count comes from S2's own kept cells: genes those cells never express stay zero
  k2 <- labels$kept & labels$sample == "S2"
  silent <- Matrix::rowSums(qc[, labels$cell[k2]]) == 0
  expect_true(all(pb$bulk[silent, "S2"] == 0))
  expect_equal(pb$summary$n_cells[pb$summary$sample == "S2"], sum(k2))
  # library size is a resample of the same number of cells: same order as the plain sum
  expect_lt(abs(log(sum(pb$bulk[, "S2"]) / sum(qc[, labels$cell[k2]]))), 0.3)
})

test_that("make_pseudobulk (generated) uses generate_samples compositions", {
  skip_if_not_installed("cellGeometry")
  pb <- make_pseudobulk(qc, labels, states,
                        opt = list(min_cells_per_sample = 50, restrict_to_atlas_genes = FALSE,
                                   simulate = list(samples = "generated", seed = 3,
                                                   generated = list(n = 12, method = "dirichlet"))))
  expect_equal(ncol(pb$bulk), ncol(pb$truth))
  expect_lte(ncol(pb$bulk), 12)
  expect_equal(unname(colSums(pb$truth)), rep(1, ncol(pb$truth)))
  expect_true(all(pb$truth["CD8_c1_Tex", ] == 0))
  expect_gt(stats::sd(pb$truth["CD4_c0_Tcm", ]), 0.05)           # compositions actually vary
  expect_error(make_pseudobulk(qc, labels, states, list(min_cells_per_sample = 50,
                 simulate = list(samples = "bogus"))), "observed")
})

test_that("make_pseudobulk restricts genes, rejects unknown labels and other scopes", {
  skip_if_not_installed("cellGeometry")
  opt <- list(scope = "tcells", min_cells_per_sample = 50, restrict_to_atlas_genes = TRUE)
  expect_error(make_pseudobulk(qc, labels, states, opt, atlas_genes = g_all[1:50]),
               "genes shared")                                   # <1000 shared
  big <- qc; rownames(big) <- sprintf("G%04d", seq_len(nrow(big)))
  big <- rbind(big, Matrix::rsparsematrix(1200, nq, 0.01))
  rownames(big)[-(1:150)] <- sprintf("H%04d", 1:1200)
  pb <- make_pseudobulk(big, labels, states, opt, atlas_genes = c(rownames(big)[1:1100], "NOT_THERE"))
  expect_equal(nrow(pb$bulk), 1100)
  bad <- labels; bad$label[which(bad$kept)[1]] <- "CD4_c9_Ghost"
  expect_error(make_pseudobulk(qc, bad, states, list(min_cells_per_sample = 50)), "not in the reference")
  expect_error(make_pseudobulk(qc, labels, states, list(scope = "all")), "not implemented")
})

test_that("real_bulk_truth pairs bulk columns with single-cell samples", {
  rb <- matrix(rpois(150 * 4, 50), 150, dimnames = list(rownames(qc), c("B1", "B2", "B3", "other")))
  opt <- list(min_cells_per_sample = 50, restrict_to_atlas_genes = FALSE)
  r <- real_bulk_truth(rb, labels, states, opt, sample_map = list(B1 = "S1", B2 = "S2", B3 = "tiny"))
  expect_identical(colnames(r$bulk), c("B1", "B2"))              # 'tiny' too small, 'other' unmapped
  k1 <- labels$kept & labels$sample == "S1"
  expect_equal(r$truth["CD4_c0_Tcm", "B1"], sum(k1 & labels$label %in% "CD4_c0_Tcm") / sum(k1))
  expect_identical(r$summary$sc_sample, c("S1", "S2"))
  colnames(rb)[1:2] <- c("S1", "S2")                              # identical names need no map
  expect_identical(colnames(real_bulk_truth(rb, labels, states, opt)$bulk), c("S1", "S2"))
  expect_error(real_bulk_truth(rb, labels, states, opt, sample_map = list(B9 = "S9")), "sample_map")
})

test_that("read_bulk_counts strips ID prefixes and sums duplicate symbols", {
  f <- file.path(tmp, "bulk.tsv")
  m <- matrix(c(1, 2, 3, 4, 5, 6), 3, dimnames = list(c("ENSG01_A", "ENSG02_B", "ENSG03_A"), c("x", "y")))
  write_tsv_matrix(m, f)
  r <- read_bulk_counts(f, strip_prefix = "^ENSG[0-9.]+_")
  expect_equal(r["A", "x"], 4); expect_equal(r["B", "y"], 5)
  expect_warning(read_bulk_counts(f <- { m2 <- m + 0.5; write_tsv_matrix(m2, file.path(tmp, "tpm.tsv")) }),
                 "not integer")
})

# ---- collect ----------------------------------------------------------------
fake_fit <- function(truth, res, noise = 0.03, se = TRUE) {
  est <- renorm_cols(pmax(truth + matrix(rnorm(length(truth), 0, noise), nrow(truth)), 0), 1)
  dimnames(est) <- dimnames(truth)
  f <- list(method = "COMPASS", resolution = res, props = est, runtime = 1)
  if (se) {
    f$se <- matrix(0.02, nrow(est), ncol(est), dimnames = dimnames(est))
    f$lower <- pmax(est - 0.04, 0); f$upper <- est + 0.04; f$se_type <- "var.e"; f$rdf <- 200
  }
  f
}
truth1 <- renorm_cols(matrix(runif(4 * 6), 4, dimnames = list(states, paste0("S", 1:6))), 1)
truth2 <- renorm_cols(matrix(runif(4 * 6), 4, dimnames = list(states, paste0("S", 1:6))), 1)
scoring <- list(scale = 100, coverage_level = 0.95, se_bars = "ci", ci_style = "none",
                split_by_lineage = TRUE, metric_ci_draws = 200)

test_that("collect_benchmark scores per resolution and draws the figures", {
  od <- file.path(tmp, "collect")
  f1 <- file.path(tmp, "a.fit.rds"); saveRDS(fake_fit(truth1, "depth1"), f1)
  f2 <- file.path(tmp, "b.fit.rds"); saveRDS(fake_fit(truth2, "depth2"), f2)
  pooled <- collect_benchmark(c(f1, f2), list(depth1 = truth1, depth2 = truth2), od, scoring,
                              abundance_kind = list(COMPASS = "cell"),
                              compartments = c("CD4", "CD8"))
  expect_setequal(unique(pooled$resolution), c("depth1", "depth2"))
  expect_setequal(unique(pooled$lineage), c("All", "CD4", "CD8"))
  for (f in c("metrics_pooled.csv", "metrics_per_state.csv", "coverage_overall.csv",
              "fig_metrics_bars.png", "fig_metrics_bars_by_lineage.png", "fig_compass_se.png",
              "fig_scatter.png"))
    expect_true(file.exists(file.path(od, f)), info = f)
  expect_gt(min(pooled$r2[pooled$lineage == "All"]), 0.5)  # small noise -> good fit
})

test_that("collect_benchmark scores a state the method did not report as zero", {
  od <- file.path(tmp, "collect_legacy")
  ff <- fake_fit(truth1, "depth1", se = FALSE)
  ff$props <- renorm_cols(ff$props[-4, , drop = FALSE], 1)          # drop one state
  f1 <- file.path(tmp, "c.fit.rds"); saveRDS(ff, f1)
  pooled <- collect_benchmark(f1, list(depth1 = truth1), od, scoring, compartments = c("CD4", "CD8"))
  expect_true(file.exists(file.path(od, "metrics_pooled.csv")))
  expect_equal(nrow(dplyr::filter(pooled, lineage == "All")), 1)
})

# ---- step scripts end to end (params.json in, files out) --------------------
run_script <- function(script, params, args = character(0), wd) {
  dir.create(wd, showWarnings = FALSE, recursive = TRUE)
  jsonlite::write_json(params, file.path(wd, "params.json"), auto_unbox = TRUE, null = "null")
  rs <- file.path(R.home("bin"), "Rscript")
  out <- system2(rs, c(file.path(PIPE, "scripts", script), "--params", "params.json", args),
                 stdout = TRUE, stderr = TRUE)
  st <- attr(out, "status") %||% 0L
  old <- setwd(wd); on.exit(setwd(old))
  if (st != 0) cat(out, sep = "\n")
  st
}

test_that("scripts/merge_atlas.R writes the merged atlas and its summaries", {
  wd <- file.path(tmp, "s_merge")
  dir.create(file.path(wd, "in01"), recursive = TRUE); dir.create(file.path(wd, "in02"))
  file.copy(f4, file.path(wd, "in01", "CD4.rds")); file.copy(f8, file.path(wd, "in02", "CD8.rds"))
  p <- list(name = "t", assay = "RNA", feature_join = "intersect", sample_col = "batch",
            min_cells_per_state = 10, summary_columns = c("TissueType", "CancerType", "batch", "lineage"),
            labels = list(depth1 = list(CD4 = "depth1_label", CD8 = "depth1_label")),
            inputs = list(CD4 = "in01/CD4.rds", CD8 = "in02/CD8.rds"))
  old <- setwd(wd); on.exit(setwd(old))
  expect_equal(run_script("merge_atlas.R", p, wd = wd), 0)
  for (f in c("merged.rds", "metadata_summary.tsv", "state_counts.tsv", "genes.txt"))
    expect_true(file.exists(file.path(wd, f)), info = f)
  sc <- readr::read_tsv(file.path(wd, "state_counts.tsv"), show_col_types = FALSE)
  expect_true(all(c("resolution", "state", "CancerType", "n_cells") %in% names(sc)))
  expect_equal(sum(sc$n_cells), 120)
  expect_length(readLines(file.path(wd, "genes.txt")), 100)
})

test_that("scripts/bulk.R (pseudo-bulk and real bulk) and scripts/collect.R run from params.json", {
  skip_if_not_installed("cellGeometry")
  wd <- file.path(tmp, "s_pb"); dir.create(wd)
  q <- CreateSeuratObject(counts = qc); saveRDS(q, file.path(wd, "query.rds"))
  readr::write_tsv(labels, file.path(wd, "labels.tsv.gz"))
  writeLines(states, file.path(wd, "states.txt")); writeLines(rownames(qc), file.path(wd, "genes.txt"))
  old <- setwd(wd); on.exit(setwd(old))
  # restrict_to_atlas_genes needs >= 1000 shared genes; this toy query has 150
  pbo <- list(scope = "labelled", min_cells_per_sample = 50, restrict_to_atlas_genes = FALSE,
              simulate = list(samples = "observed"))
  # real bulk first (its outputs are overwritten by the pseudo-bulk run below)
  rb <- matrix(rpois(150 * 2, 50), 150, dimnames = list(rownames(qc), c("B1", "B2")))
  write_tsv_matrix(rb, file.path(wd, "real_bulk.tsv"))
  pr <- list(context = "pbmc", resolution = "depth1", bulk_kind = "bulk", pseudobulk = pbo,
             bulk = list(sample_map = list(B1 = "S1", B2 = "S2"), strip_prefix = NULL))
  expect_equal(run_script("bulk.R", pr, c("--query", "query.rds", "--labels", "labels.tsv.gz",
                                         "--states", "states.txt", "--genes", "genes.txt",
                                         "--bulk", "real_bulk.tsv"), wd), 0)
  expect_identical(colnames(readRDS(file.path(wd, "bulk.rds"))), c("B1", "B2"))
  p <- list(context = "skcm", resolution = "depth1", bulk_kind = "pseudobulk", pseudobulk = pbo)
  expect_equal(run_script("bulk.R", p, c("--query", "query.rds", "--labels", "labels.tsv.gz",
                                        "--states", "states.txt", "--genes", "genes.txt"), wd), 0)
  tr <- readRDS(file.path(wd, "truth.rds"))
  expect_identical(rownames(tr), states)
  expect_true(file.exists(file.path(wd, "bulk_summary.tsv")))

  file.rename(file.path(wd, "truth.rds"), file.path(wd, "depth1.truth.rds"))
  fit <- fake_fit(tr, "depth1"); saveRDS(fit, file.path(wd, "skcm__depth1__COMPASS.fit.rds"))
  saveRDS(stats::setNames(c(9000, 8000, 12000, 11000), states), file.path(wd, "depth1.lib_per_state.rds"))
  pc <- list(context = "skcm", scoring = scoring, abundance_kind = list(COMPASS = "cell"),
             compartments = c("CD4", "CD8"))
  expect_equal(run_script("collect.R", pc, c("--fits", "skcm__depth1__COMPASS.fit.rds",
                                            "--truths", "depth1=depth1.truth.rds",
                                            "--libs", "depth1=depth1.lib_per_state.rds"), wd), 0)
  m <- readr::read_csv(file.path(wd, "metrics_pooled_with_context.csv"), show_col_types = FALSE)
  expect_true(all(m$context == "skcm"))
  expect_true(file.exists(file.path(wd, "fig_metrics_bars.png")))
})

cat("\nall step tests done\n")

# ---- query filters on a lazy DuckDB table (as CuratedAtlasQueryR returns) ----
test_that("apply_query_filters translates include / like / exclude to SQL", {
  skip_if_not_installed("duckdb"); skip_if_not_installed("dbplyr")
  source(file.path(PIPE, "lib", "04_query.R"))
  con <- DBI::dbConnect(duckdb::duckdb()); on.exit(DBI::dbDisconnect(con, shutdown = TRUE))
  df <- data.frame(cell_ = 1:8,
                   disease = c("melanoma", "melanoma", "cutaneous melanoma", "normal",
                               "melanoma", "lung adenocarcinoma", "melanoma", "melanoma"),
                   tissue_harmonised = c("skin", "lymph node", "skin", "skin", "blood", "lung",
                                         "skin of back", "skin"),
                   dataset_id = c("d1", "d1", "d2", "d3", "d1", "d4", "d5", "d5"),
                   cell_type_harmonised = c("cd8 tem", "b", "cd4 tcm", "cd8 tem", "treg", "cd8 tem",
                                            "cd4 tcm", "cd8 tem"))
  DBI::dbWriteTable(con, "meta", df)
  lazy <- dplyr::tbl(con, "meta")
  q <- list(include = list(disease = c("melanoma", "cutaneous melanoma")),
            like = list(tissue_harmonised = c("skin%", "lymph%")),
            exclude = list(dataset_id = "d5"),
            prefilter_cell_types = c("cd8 tem", "cd4 tcm"))
  out <- dplyr::collect(apply_query_filters(lazy, q))
  expect_setequal(out$cell_, c(1L, 3L))    # 2: B cell; 4: normal; 5: blood; 6: lung; 7-8: d5
  expect_error(apply_query_filters(lazy, list(include = list(nope = "x"))), "not in CuratedAtlasQueryR")
  # empty blocks are no-ops
  expect_equal(nrow(dplyr::collect(apply_query_filters(lazy, list(include = list(), like = list(x = character(0)))))), 8)
})
cat("\nquery filter test done\n")

# ---- simulation contexts (sigNATURE-shaped records) --------------------------
test_that("scripts/simulation.R sums compartment bulks and builds the truth from COUNTS", {
  wd <- file.path(tmp, "s_sim"); dir.create(wd)
  g <- sprintf("G%03d", 1:50); smp <- c("S1", "S2", "S3")
  mk <- function(states, n) list(
    sim_bulk   = matrix(rpois(50 * 3, 20), 50, dimnames = list(g, smp)),
    sim_counts = matrix(n, 3, length(states), byrow = TRUE, dimnames = list(smp, states)),
    sim_percent = NULL)
  cd4 <- mk(c("CD4_a", "CD4_b"), c(600, 400)); cd8 <- mk(c("CD8_a", "CD8_b"), c(100, 100))
  saveRDS(cd4, file.path(wd, "cd4.rds")); saveRDS(cd8, file.path(wd, "cd8.rds"))
  old <- setwd(wd); on.exit(setwd(old))
  p <- list(context = "sim", resolution = "depth1",
            simulation = list(bulk_slot = "sim_bulk", truth_slot = "sim_counts", merge = "sum"))
  expect_equal(run_script("simulation.R", p, c("--files", "CD4=cd4.rds", "CD8=cd8.rds"), wd), 0)
  b <- readRDS(file.path(wd, "bulk.rds")); tr <- readRDS(file.path(wd, "truth.rds"))
  expect_equal(b, cd4$sim_bulk + cd8$sim_bulk)
  # 1000 CD4 + 200 CD8 cells: CD4 share 1000/1200, NOT the 50/50 percentages give
  expect_equal(unname(colSums(tr[c("CD4_a", "CD4_b"), ])), rep(1000 / 1200, 3))
  expect_equal(readLines(file.path(wd, "states.txt")), rownames(tr))
  expect_null(readRDS(file.path(wd, "lib_per_state.rds")))
})
cat("\nsimulation test done\n")
