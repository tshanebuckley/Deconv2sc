# ---------------------------------------------------------------------------
# 05_label_transfer.R -- ProjecTILs onto the context-filtered label atlas
#
# GATE (steps/label_transfer.yml `gate:`). With gate.enabled the query is
# first filtered by an scGate model (default: human generic T cells), so
# non-T cells are removed rather than forced into the nearest T state. Turn
# it off to label every cell -- e.g. a reference that is not T cells, or a
# gate applied upstream. gate.scgate_model can name any model in the scGate
# database (path of keys, e.g. [human, generic, Bcell]).
#
# REFERENCE (one per context x resolution)
#   context cells -> drop states below min_cells -> cap cells per state ->
#   [STACAS integration over study batch] -> HVG / scale / PCA ->
#   make.reference(annotation.column = resolution_<r>, scGate T-cell model)
#
#   Integration matters: ProjecTILs labels by nearest neighbours in the
#   reference PCA space, and TCellMap's CD4 and CD8 atlases were integrated
#   separately, so a plain merge keeps study-of-origin structure.
#
# PROJECTION
#   Run.ProjecTILs(query, ref, filter.cells = gate.enabled, split.by = sample)
#     filter.cells  the scGate gate (see GATE above)
#     split.by      each sample projected separately (per-sample correction)
#   -> functional.cluster (NA below min.confidence), functional.cluster.conf
#
# The label table keeps EVERY query cell with how far it got:
#   gate_pass  passed scGate (all TRUE when the gate is off)
#   label      ProjecTILs call (NA = no call)
#   conf       confidence         kept   gate_pass & conf >= keep threshold
# so the removal at each step is visible per sample, not just the survivors.
# ---------------------------------------------------------------------------

.load_projectils <- function() {
  suppressPackageStartupMessages({ library(Seurat); library(ProjecTILs) })
}

#' Fetch an scGate model by path, e.g. c("human","generic","Tcell").
#' @param db_dir a pre-downloaded scGate model database (gate.scgate_db; the
#'   container ships one at /opt/scgate_db). NULL: use /opt/scgate_db if it
#'   exists, else download (needs internet on the node).
scgate_model <- function(path, db_dir = NULL) {
  suppressPackageStartupMessages(library(scGate))
  if (is.null(db_dir) && dir.exists("/opt/scgate_db")) db_dir <- "/opt/scgate_db"
  db <- if (!is.null(db_dir)) {
    if (!dir.exists(db_dir)) stop("gate.scgate_db not found: ", db_dir)
    scGate::get_scGateDB(destination = db_dir, force_update = FALSE)
  } else scGate::get_scGateDB()
  m <- db
  for (p in path) {
    if (is.null(m[[p]])) stop("scGate model path '", paste(path, collapse = "/"),
                              "' not found; available at this level: ",
                              paste(names(m), collapse = ", "))
    m <- m[[p]]
  }
  m
}

#' Context-filtered reference for one resolution.
#' @param atlas   merged TCM Seurat object
#' @param filters context atlas filter (column -> values)
#' @param res_col harmonised label column, e.g. "resolution_depth1"
#' @param opt     steps/label_transfer.yml $reference
#' @return list(ref, states, dropped, lib_per_state, summary)
build_context_reference <- function(atlas, filters, res_col, opt, gate = list(enabled = TRUE),
                                    assay = "RNA") {
  .load_projectils()
  md   <- atlas@meta.data
  keep <- filter_by_values(md, filters, "atlas") & !is.na(md[[res_col]])
  st   <- as.character(md[[res_col]])

  # per-context minimum
  tb <- table(st[keep])
  minc <- opt$min_cells_per_state %||% 50
  dropped <- names(tb)[tb < minc]
  if (length(dropped))
    say(sprintf("reference: %d state(s) below %d cells in this context, left out: %s",
                length(dropped), minc, paste(dropped, collapse = ", ")))
  keep <- keep & !st %in% dropped
  states <- sort(setdiff(names(tb), dropped))
  if (length(states) < 2) stop("reference: fewer than 2 states left in this context")

  # library size per state on the FULL context (all genes, before capping):
  # converts mRNA fractions to cell fractions for methods that need it
  counts_all <- get_counts(atlas, assay = assay)
  idx_all <- which(keep)
  lib_per_state <- tapply(Matrix::colSums(counts_all[, idx_all, drop = FALSE]), st[idx_all], mean)
  rm(counts_all); gc(verbose = FALSE)

  # cap cells per state for building
  idx <- which(keep)
  mx  <- opt$max_cells_per_state
  if (!is.null(mx)) {
    set.seed(opt$seed %||% 1234L)
    idx <- sort(unlist(lapply(split(idx, st[idx]), function(i)
      if (length(i) > mx) sample(i, mx) else i), use.names = FALSE))
  }
  say(sprintf("reference: %d cells across %d states (%d before capping)",
              length(idx), length(states), sum(keep)))
  ref <- subset(atlas, cells = colnames(atlas)[idx])
  DefaultAssay(ref) <- assay
  ref$functional.cluster.source <- as.character(ref@meta.data[[res_col]])

  nf  <- opt$nfeatures %||% 2000
  ndim <- opt$ndim %||% 40
  integ <- opt$integration %||% "none"
  bcol <- opt$batch_col %||% "batch"
  if (identical(integ, "stacas") && bcol %in% colnames(ref@meta.data) &&
      dplyr::n_distinct(ref@meta.data[[bcol]]) > 1) {
    suppressPackageStartupMessages(library(STACAS))
    say("reference: STACAS integration over '", bcol, "' (",
        dplyr::n_distinct(ref@meta.data[[bcol]]), " batches)")
    ref <- NormalizeData(ref, verbose = FALSE)
    obj.list <- SplitObject(ref, split.by = bcol)
    # batches too small to anchor are folded into the largest one
    sz <- vapply(obj.list, ncol, integer(1))
    small <- names(sz)[sz < 100]
    if (length(small)) {
      say("reference: merging ", length(small), " batch(es) with <100 cells into the largest")
      big <- names(which.max(sz))
      ref@meta.data[[bcol]][ref@meta.data[[bcol]] %in% small] <- big
      obj.list <- SplitObject(ref, split.by = bcol)
    }
    ref <- STACAS::Run.STACAS(obj.list, dims = 1:ndim, anchor.features = nf,
                              cell.labels = "functional.cluster.source", verbose = FALSE)
    DefaultAssay(ref) <- "integrated"
    ref_assay <- "integrated"
  } else {
    if (identical(integ, "stacas")) say("reference: one batch only -- no integration")
    ref <- NormalizeData(ref, verbose = FALSE)
    ref <- FindVariableFeatures(ref, nfeatures = nf, verbose = FALSE)
    ref <- ScaleData(ref, verbose = FALSE)
    ref_assay <- assay
  }
  ref <- RunPCA(ref, npcs = ndim, verbose = FALSE)
  ref <- RunUMAP(ref, reduction = "pca", dims = 1:ndim, seed.use = opt$seed %||% 1234L,
                 verbose = FALSE)

  ref <- ProjecTILs::make.reference(
    ref = ref, assay = ref_assay, assay.raw = assay,
    atlas.name = "TCM_context", annotation.column = "functional.cluster.source",
    recalculate.umap = isTRUE(opt$recalculate_umap %||% TRUE),
    ndim = ndim, nfeatures = nf, seed = opt$seed %||% 1234L,
    scGate.model.human = if (isTRUE(gate$enabled %||% TRUE))
                           scgate_model(gate$scgate_model %||% c("human", "generic", "Tcell"),
                                        db_dir = gate$scgate_db)
                         else NULL)

  summ <- tibble::tibble(state = names(tb), n_context = as.integer(tb),
                         in_reference = names(tb) %in% states,
                         n_reference = as.integer(table(factor(ref$functional.cluster, levels = names(tb)))))
  list(ref = ref, states = states, dropped = dropped,
       lib_per_state = lib_per_state, summary = summ)
}

#' Project the query and return the per-cell label table.
#' @param query Seurat object (raw counts) with `.sample`
#' @param ref   ProjecTILs reference from build_context_reference()
#' @param opt   steps/label_transfer.yml (whole file: gate, projection, keep)
project_query <- function(query, ref, opt) {
  .load_projectils()
  po <- opt$projection %||% list()
  gate_on <- isTRUE(opt$gate$enabled %||% TRUE)
  say("projection: gate ", if (gate_on) paste0("ON (scGate ", paste(opt$gate$scgate_model %||%
      c("human", "generic", "Tcell"), collapse = "/"), ")") else "OFF -- every cell is eligible for a label")
  thr <- opt$keep$min_confidence %||% 0.5
  DefaultAssay(query) <- "RNA"

  # tiny samples cannot be projected on their own
  split <- isTRUE(po$split_by_sample %||% TRUE)
  if (split) {
    n <- table(query$.sample)
    tiny <- names(n)[n < 20]
    if (length(tiny)) say("projection: ", length(tiny), " sample(s) under 20 cells skipped")
    query <- subset(query, cells = colnames(query)[!query$.sample %in% tiny])
  }

  proj <- ProjecTILs::Run.ProjecTILs(
    query, ref = ref,
    filter.cells   = gate_on,
    split.by       = if (split) ".sample" else NULL,
    k              = po$k %||% 5,
    min.confidence = po$min_confidence %||% 0.2,
    ncores         = po$ncores %||% 1)

  lab <- tibble::tibble(cell = colnames(query), sample = as.character(query$.sample))
  got <- tibble::tibble(cell  = colnames(proj),
                        label = as.character(proj$functional.cluster),
                        conf  = as.numeric(proj$functional.cluster.conf))
  lab <- dplyr::left_join(lab, got, by = "cell") |>
    dplyr::mutate(gate_pass = .data$cell %in% got$cell,
                  kept = .data$gate_pass & !is.na(.data$label) &
                         !is.na(.data$conf) & .data$conf >= thr)
  say(sprintf("projection: %d cells -> %d passed the gate -> %d labelled -> %d kept (conf >= %.2f)",
              nrow(lab), sum(lab$gate_pass), sum(!is.na(lab$label)), sum(lab$kept), thr))
  lab
}

#' Per-sample accounting of where cells were lost.
label_summary <- function(lab) {
  lab |>
    dplyr::group_by(.data$sample) |>
    dplyr::summarise(n_cells = dplyr::n(),
                     n_gate_pass = sum(.data$gate_pass),
                     n_labelled = sum(!is.na(.data$label)),
                     n_kept = sum(.data$kept),
                     frac_kept_of_gated = ifelse(.data$n_gate_pass > 0,
                                                  .data$n_kept / .data$n_gate_pass, NA_real_),
                     .groups = "drop")
}
