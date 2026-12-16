# ---------------------------------------------------------------------------
# 01_atlas.R -- merge per-lineage atlases into one reference
#
# Used by `compass merge-atlas` (scripts/merge_atlas.R). Generic over the
# lineages named in the atlas config (TCellMap: CD4 + CD8).
#
#  1. BARCODE COLLISION.  The same 10x barcode routinely appears in several
#     objects; merge(add.cell.ids=) prefixes them so cells stay distinct.
#  2. FEATURE SET.  merge() takes the UNION of rownames and zero-fills; a gene
#     absent from one object was usually FILTERED, not measured as zero, so
#     "intersect" (default) keeps only genes present in every object.
#  3. LABELS.  Each object may name its annotation columns differently; the
#     atlas config maps them, and this writes harmonised `resolution_<key>`
#     columns plus `lineage`.
# ---------------------------------------------------------------------------

#' Merge per-lineage TCellMap objects into one reference.
#'
#' @param inputs     named list, lineage -> path to a Seurat RDS (e.g. CD4, CD8)
#' @param out        path the merged RDS is written to (NULL = do not write)
#' @param label_map  named list, lineage -> named list(resolution -> column)
#'                   e.g. list(CD4 = list(depth1 = "depth1_label"), CD8 = ...)
#' @param sample_col replicate / study column; NULL -> one pseudo-donor per lineage
#' @param min_cells  states below this (atlas-wide) get resolution_<r>_keep = FALSE
#' @param cell_prefix named character, lineage -> barcode prefix (default: lineage)
#' @return the merged Seurat object with `lineage` and `resolution_<r>` columns
merge_tcm_atlas <- function(inputs, out = NULL, label_map, assay = "RNA",
                            feature_join = "intersect", sample_col = NULL,
                            min_cells = 0L, cell_prefix = NULL, project = "tcm") {
  # the TCellMap objects carry a v3 Assay registered to the Seurat package,
  # so full Seurat (not just SeuratObject) is needed to read and merge them
  suppressPackageStartupMessages(library(Seurat))
  lins <- names(inputs)
  if (is.null(lins) || any(!nzchar(lins))) stop("merge_tcm_atlas(): inputs must be named by lineage")
  miss <- setdiff(lins, names(label_map))
  if (length(miss)) stop("merge_tcm_atlas(): no label columns for lineage(s) ", paste(miss, collapse = ", "))
  cell_prefix <- cell_prefix %||% stats::setNames(lins, lins)

  # -- 1. read + harmonise metadata on each object BEFORE merging ------------
  if (is.null(sample_col)) {
    say(
      "atlas: sample_col is null -- MuSiC and Bisque will see one pseudo-donor ",
      "per lineage. MuSiC loses its cross-subject variance weighting (it ",
      "degrades toward NNLS); set atlas$sample_col if TCellMap has a donor column."
    )
  }
  objs <- list()
  for (L in lins) {
    f <- inputs[[L]]
    if (!file.exists(f)) stop("atlas: ", L, " input not found: ", f)
    say("atlas: reading ", L, " <- ", basename(f))
    o <- readRDS(f)
    if (!inherits(o, "Seurat")) stop("atlas: ", L, " is not a Seurat object")
    objs[[L]] <- .stamp_labels(o, label_map[[L]], lineage = L, sample_col = sample_col)
    rm(o)
    gc(verbose = FALSE)
  }

  # -- 2. reconcile the feature space ---------------------------------------
  feats <- lapply(objs, function(o) rownames(o[[assay]]))
  shared <- Reduce(intersect, feats)
  say(sprintf(
    "atlas: features %s, shared=%d",
    paste(sprintf("%s=%d", lins, lengths(feats)), collapse = " "), length(shared)
  ))
  if (identical(feature_join, "intersect")) {
    if (!length(shared)) {
      stop(
        "atlas: inputs share no features -- ",
        "are they on the same gene annotation?"
      )
    }
    dropped <- length(Reduce(union, feats)) - length(shared)
    if (dropped > 0) {
      say(sprintf("atlas: dropping %d features not present in every object", dropped))
    }
    objs <- lapply(objs, function(o) subset(o, features = shared))
  } else {
    say(
      "atlas: feature_join='union' -- genes missing from one object will be ",
      "zero-filled. Make sure that is what you want (see header note 2)."
    )
  }

  # -- 3. merge --------------------------------------------------------------
  say("atlas: merging ", paste(lins, collapse = " + "))
  merged <- if (length(objs) == 1L) {
    SeuratObject::RenameCells(objs[[1]], add.cell.id = cell_prefix[[lins[1]]])
  } else {
    merge(objs[[1]],
      y = unname(objs[-1]),
      add.cell.ids = unname(as.character(cell_prefix[lins])), project = project
    )
  }
  rm(objs)
  gc(verbose = FALSE)

  # Seurat v5 keeps the inputs as separate layers (counts.1, counts.2).
  # Everything downstream pulls one counts matrix, so fuse them now.
  if (seurat_v5()) {
    merged <- tryCatch(SeuratObject::JoinLayers(merged, assay = assay),
      error = function(e) {
        say("atlas: JoinLayers skipped (", conditionMessage(e), ")")
        merged
      }
    )
  }
  DefaultAssay(merged) <- assay

  # -- 4. flag rare states, per resolution ----------------------------------
  for (res in names(label_map[[1]])) {
    col <- paste0("resolution_", res)
    tb <- table(merged@meta.data[[col]])
    bad <- names(tb)[tb < min_cells]
    if (length(bad)) {
      say(sprintf(
        "atlas: [%s] %d state(s) below %d cells flagged: %s",
        res, length(bad), min_cells, paste(bad, collapse = ", ")
      ))
    }
    merged@meta.data[[paste0(col, "_keep")]] <-
      !merged@meta.data[[col]] %in% bad & !is.na(merged@meta.data[[col]])
  }

  dcol <- sample_col %||% ".donor"
  say(sprintf(
    "atlas: merged %d features x %d cells, %d donor group(s)",
    nrow(merged), ncol(merged),
    dplyr::n_distinct(merged@meta.data[[dcol]])
  ))

  if (!is.null(out)) {
    dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)
    saveRDS(merged, out)
    say("atlas: cached -> ", out)
  }
  merged
}

# Write lineage + harmonised resolution columns onto one object.
.stamp_labels <- function(obj, map, lineage, sample_col) {
  md <- obj@meta.data
  if (is.null(sample_col)) {
    md$.donor <- paste0(lineage, "_pseudodonor")
  } else if (!sample_col %in% colnames(md)) {
    stop(sprintf(
      "[%s] sample_col '%s' not in meta.data. Available: %s",
      lineage, sample_col, paste(colnames(md), collapse = ", ")
    ))
  }
  for (res in names(map)) {
    src <- map[[res]]
    if (!src %in% colnames(md)) {
      stop(sprintf(
        "[%s] label column '%s' (resolution '%s') not in meta.data. Available: %s",
        lineage, src, res, paste(colnames(md), collapse = ", ")
      ))
    }
    md[[paste0("resolution_", res)]] <- as.character(md[[src]])
  }
  md$lineage <- lineage
  obj@meta.data <- md
  obj
}
