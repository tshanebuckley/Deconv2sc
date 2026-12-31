# ---------------------------------------------------------------------------
# 41_study_methods.R -- references and deconvolution methods for `compass study`
#
# Every method takes the same inputs and returns the same table:
#   ref   list(X = genes x cells raw counts, state = labels, subject = donors/units)
#   bulk  genes x samples matrix (counts or TPM, as the dataset gives it)
#   bulk_type  "real" (sequenced bulk) or "pseudo" (summed single cells); cellGeometry
#              takes its settings$real / settings$pseudo block from it
# -> tibble(sample, state, est), est summing to 1 per sample; cellGeometry also
#    returns est_cells (its estimate in numbers of cells; NA for other methods).
# Methods that need several reference subjects get the reference units as
# subjects (held-out / full) or three random pseudo-subjects (own).
# ---------------------------------------------------------------------------

#' Deterministic seed for a (unit, level, reference) so every method, and
#' scripts/cibersortx_inputs.R, draws the same reference cells.
ref_seed <- function(seed, ...) {
  key <- paste(c(seed, ...), collapse = "|")
  as.integer(strtoi(substr(digest::digest(key, algo = "xxhash32"), 1, 7), 16L))
}

#' Reference cells for one held-out unit: states under min_cells dropped,
#' at most max_per_state cells per state.
#' `draw` > 1 gives an independent draw; draw 1 keeps the original seed key, so it matches
#' the CIBERSORTx inputs and earlier runs.
reference_cells <- function(meta, level, unit, reference, min_cells = 20, max_per_state = 1000, seed = 1, draw = 1) {
  pool <- switch(reference,
    heldout = outside_group(meta, unit),   # also leaves out units of the same group (donor)
    full = rep(TRUE, nrow(meta)),
    own = meta$unit == unit,
    stop("unknown reference ", reference)
  )
  d <- meta[pool & !is.na(meta[[level]]), c("cell", "unit", level)]
  names(d)[3] <- "state"
  set.seed(if (draw == 1) ref_seed(seed, unit, level, reference) else ref_seed(seed, unit, level, reference, paste0("draw", draw)))
  d |>
    dplyr::group_by(state) |>
    dplyr::filter(dplyr::n() >= min_cells) |>
    dplyr::slice_sample(n = max_per_state) |>
    dplyr::ungroup()
}

ref_subjects <- function(rc, reference, seed = 1) {
  if (reference == "own" || length(unique(rc$unit)) < 2) {
    set.seed(seed)
    return(paste0("ps", sample(1:3, nrow(rc), replace = TRUE)))
  }
  rc$unit
}

.norm_rows <- function(m) m / pmax(rowSums(m), 1e-300)
.as_long <- function(m) {   # samples x states matrix -> long tibble
  m <- .norm_rows(as.matrix(m))
  tibble::tibble(sample = rep(rownames(m), ncol(m)), state = rep(colnames(m), each = nrow(m)), est = as.vector(m))
}
.dup <- function(b) if (ncol(b) == 1) cbind(b, `__dup` = b[, 1]) else b
.undup <- function(m) m[!grepl("__dup$", rownames(m)), , drop = FALSE]

# ---- cellGeometry (COMPASS) -------------------------------------------------
run_cellgeometry <- function(ref, bulk, bulk_type, opt, overrides, work_dir) {
  dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
  md <- data.frame(state = ref$state, row.names = colnames(ref$X))
  so <- SeuratObject::CreateSeuratObject(counts = ref$X, meta.data = md)
  mk <- do.call(build_cell_markers, c(list(so, label = "state", cores = 1, verbose = FALSE), opt$markers %||% list()))
  mkf <- file.path(work_dir, "markers.rds"); saveRDS(mk, mkf)
  invisible(capture.output(run_compass_fit(.dup(bulk), mkf, opt, bulk_type = bulk_type, scoring = list(), work_dir = work_dir, overrides = overrides)))
  x <- .undup(as.matrix(utils::read.csv(file.path(work_dir, "compass/cell_counts.csv"), row.names = 1, check.names = FALSE)))
  # proportions for scoring, plus cellGeometry's own output in numbers of cells
  dplyr::mutate(.as_long(x), est_cells = as.vector(x))
}

# ---- MuSiC (weighted = Est.prop.weighted, unweighted = Est.prop.allgene) ----
run_music <- function(ref, bulk, weighted = TRUE) {
  suppressPackageStartupMessages(library(SingleCellExperiment))  # MuSiC calls counts() unqualified
  g <- intersect(rownames(bulk), rownames(ref$X))
  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(counts = ref$X[g, ]),
    colData = S4Vectors::DataFrame(celltype = ref$state, subject = ref$subject)
  )
  r <- MuSiC::music_prop(bulk.mtx = .dup(bulk[g, , drop = FALSE]), sc.sce = sce, clusters = "celltype",
                         samples = "subject", verbose = FALSE)
  .as_long(.undup(if (weighted) r$Est.prop.weighted else r$Est.prop.allgene))
}

# ---- Bisque (reference-based) -----------------------------------------------
run_bisque <- function(ref, bulk) {
  g <- intersect(rownames(bulk), rownames(ref$X))
  sc_pd <- data.frame(cellType = ref$state, SubjectName = ref$subject, row.names = colnames(ref$X))
  sc_es <- Biobase::ExpressionSet(as.matrix(ref$X[g, ]),
    phenoData = Biobase::AnnotatedDataFrame(sc_pd))
  bk_es <- Biobase::ExpressionSet(as.matrix(.dup(bulk[g, , drop = FALSE])))
  r <- BisqueRNA::ReferenceBasedDecomposition(bk_es, sc_es, markers = NULL, use.overlap = FALSE, verbose = FALSE)
  .as_long(.undup(t(r$bulk.props)))
}

# ---- BayesPrism -------------------------------------------------------------
#' n_cores: method_settings$bayesprism$n_cores, else the CPUs the task was given (cpus).
run_bayesprism <- function(ref, bulk, s = list(), cpus = 1) {
  g <- intersect(rownames(bulk), rownames(ref$X))
  sc <- t(as.matrix(ref$X[g, ]))
  mix <- t(.dup(bulk[g, , drop = FALSE]))
  sc <- BayesPrism::cleanup.genes(input = sc, input.type = "count.matrix", species = s$species %||% "hs",
    gene.group = unlist(s$gene_groups %||% list("Rb", "Mrp", "other_Rb", "chrM", "MALAT1", "chrX", "chrY")),
    exp.cells = s$exp_cells %||% 5)
  if (isTRUE(s$protein_coding %||% TRUE)) {
    sc <- BayesPrism::select.gene.type(sc, gene.type = "protein_coding")
  }
  mix <- mix[, intersect(colnames(mix), colnames(sc)), drop = FALSE]
  pr <- BayesPrism::new.prism(reference = sc, mixture = mix, input.type = "count.matrix",
    cell.type.labels = ref$state, cell.state.labels = ref$state, key = NULL,
    outlier.cut = s$outlier_cut %||% 0.01, outlier.fraction = s$outlier_fraction %||% 0.1)
  bp <- BayesPrism::run.prism(prism = pr, n.cores = as.integer(s$n_cores %||% cpus %||% 1))
  .as_long(.undup(BayesPrism::get.fraction(bp = bp, which.theta = "final", state.or.type = "type")))
}

# ---- hspe ---------------------------------------------------------------------
# Pure samples = pseudo-bulk of each (state, subject) in the reference, log2 CPM;
# mixtures = log2 CPM of the bulk. hspe estimates mRNA proportions.
run_hspe <- function(ref, bulk, s = list()) {
  g <- intersect(rownames(bulk), rownames(ref$X))
  grp <- paste(ref$state, ref$subject, sep = "||")
  pb <- as.matrix(ref$X[g, ] %*% Matrix::sparse.model.matrix(~ 0 + factor(grp)))
  colnames(pb) <- sub("^factor\\(grp\\)", "", colnames(pb))
  pb <- pb[, colSums(pb) > 0, drop = FALSE]
  lc <- function(m) log2(t(t(m) / colSums(m)) * 1e6 + 1)
  Y <- t(lc(.dup(bulk[g, , drop = FALSE])))
  refs <- t(lc(pb))
  st <- sub("\\|\\|.*$", "", colnames(pb))
  pure <- lapply(split(seq_along(st), st), identity)
  fit <- hspe::hspe(Y = Y, references = refs, pure_samples = pure,
    n_markers = s$n_markers %||% 0.1, markers = NULL, seed = s$seed %||% 1)
  .as_long(.undup(fit$estimates))
}

# ---- CIBERSORTx: read results made outside the pipeline ---------------------
# <dir>/<unit>/<level>/<reference>/<target>/CIBERSORTx_Results.txt (Fractions)
read_cibersortx <- function(dir, unit, level, reference, target) {
  d <- file.path(dir, unit, level, reference, target)
  f <- file.path(d, c("CIBERSORTx_Adjusted.txt", "CIBERSORTx_Results.txt"))  # S-mode writes Adjusted
  f <- f[file.exists(f)][1]
  if (is.na(f)) {
    f <- d
    warning("CIBERSORTx results not found: ", f)
    return(NULL)
  }
  d <- utils::read.delim(f, check.names = FALSE)
  m <- as.matrix(d[, setdiff(names(d), c("Mixture", "P-value", "Correlation", "RMSE")), drop = FALSE])
  rownames(m) <- d$Mixture
  .as_long(.undup(m))
}

#' Run one method; errors become a warning and an empty result.
run_method <- function(method, ref, bulk, bulk_type, cfg) {
  t0 <- Sys.time()
  # Bisque standardises each gene across the bulk samples, so one sample (a pseudo-bulk)
  # leaves no genes: not applicable, rather than a failure
  if (method == "bisque" && ncol(bulk) < 2) {
    say("method bisque skipped: it needs at least 2 bulk samples (here ", ncol(bulk), ")")
    return(NULL)
  }
  out <- tryCatch(
    switch(method,
      cellGeometry = run_cellgeometry(ref, bulk, bulk_type, cfg$compass_method,
                                      cfg$compass_settings[[bulk_type]] %||% list(), cfg$work_dir),
      music_weighted = run_music(ref, bulk, TRUE),
      music_unweighted = run_music(ref, bulk, FALSE),
      bisque = run_bisque(ref, bulk),
      bayesprism = run_bayesprism(ref, bulk, cfg$method_settings$bayesprism %||% list(), cpus = cfg$cpus %||% 1),
      hspe = run_hspe(ref, bulk, cfg$method_settings$hspe %||% list()),
      stop("unknown method ", method)
    ),
    error = function(e) {
      say("method ", method, " failed: ", conditionMessage(e)); warning(method, " failed: ", conditionMessage(e))
      NULL
    }
  )
  if (!is.null(out)) out$seconds <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  out
}
