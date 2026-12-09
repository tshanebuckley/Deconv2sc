# ---------------------------------------------------------------------------
# 01_prepare_tcm.R -- concatenate the CD4 and CD8 TCM Seurat objects
#
# TCM ships CD4 and CD8 as separate objects.  Everything downstream wants a
# single reference, so this runs first and caches the result.
#
# Three things this step is careful about:
#
#  1. BARCODE COLLISION.  The same 10x barcode routinely appears in both
#     objects.  `merge(add.cell.ids=)` prefixes them so cells stay distinct.
#
#  2. FEATURE SET.  Seurat's merge() takes the UNION of rownames and pads the
#     missing ones with zeros.  For deconvolution that is a silent lie: a gene
#     absent from the CD8 object's rownames was usually *filtered*, not
#     *measured as zero*.  Zero-padding it makes CD8 look like a knockout for
#     that gene and the signature matrix inherits the artefact.  Default here
#     is "intersect".  Use "union" only if you know both objects were built
#     from the same unfiltered feature space.
#
#  3. LABEL HARMONISATION.  The two objects may name their annotation columns
#     differently.  config.yml maps each one; this writes the harmonised
#     `resolution_<key>` columns the rest of the pipeline reads, plus a
#     `lineage` column (CD4 / CD8).
#
#  4. SIZE. The merged atlas is ~282,000 cells x 70,777 genes. Dense that is
#     ~160 GB and MuSiC, Bisque and BayesPrism all densify somewhere, so
#     atlas$max_cells_per_state and atlas$gene_subset are what make them
#     finish. Both are applied in atlas_slice(), AFTER the merge, so the cache
#     stays full-size and you can change either without rebuilding it.
# ---------------------------------------------------------------------------
# Seurat is attached here, inside the function, rather than at the top of the
# file: the driver sources every file, and a COMPASS-only run should not need
# Seurat installed. Reading the cached merge needs only SeuratObject.

#' @return a merged Seurat object, also written to cfg$atlas$merged_rds
prepare_tcm_atlas <- function(cfg, force = FALSE) {

  out <- cfg$atlas$merged_rds
  if (!force && file.exists(out)) {
    say("atlas: reusing cache ", out)
    suppressPackageStartupMessages(library(SeuratObject))
    return(readRDS(out))
  }
  # the TCellMap objects carry a v3 Assay registered to the Seurat package,
  # so full Seurat (not just SeuratObject) is needed to read and merge them
  suppressPackageStartupMessages(library(Seurat))

  say("atlas: reading CD4 <- ", basename(cfg$atlas$cd4_rds))
  cd4 <- readRDS(cfg$atlas$cd4_rds)
  say("atlas: reading CD8 <- ", basename(cfg$atlas$cd8_rds))
  cd8 <- readRDS(cfg$atlas$cd8_rds)

  stopifnot(inherits(cd4, "Seurat"), inherits(cd8, "Seurat"))
  assay <- cfg$atlas$assay %||% "RNA"

  # -- 1. harmonise metadata on each object BEFORE merging -------------------
  lab <- cfg$atlas$label_cols
  if (is.null(cfg$atlas$sample_col))
    say("atlas: sample_col is null -- MuSiC and Bisque will see one pseudo-donor ",
        "per lineage. MuSiC loses its cross-subject variance weighting (it ",
        "degrades toward NNLS); set atlas$sample_col if TCellMap has a donor column.")
  cd4 <- .stamp_labels(cd4, lab$cd4, lineage = "CD4", sample_col = cfg$atlas$sample_col)
  cd8 <- .stamp_labels(cd8, lab$cd8, lineage = "CD8", sample_col = cfg$atlas$sample_col)

  # -- 2. reconcile the feature space ---------------------------------------
  f4 <- rownames(cd4[[assay]])
  f8 <- rownames(cd8[[assay]])
  say(sprintf("atlas: features CD4=%d CD8=%d shared=%d",
              length(f4), length(f8), length(intersect(f4, f8))))

  if (identical(cfg$atlas$feature_join, "intersect")) {
    keep <- intersect(f4, f8)
    if (!length(keep)) stop("CD4 and CD8 objects share no features -- ",
                            "are they on the same gene annotation?")
    dropped <- length(union(f4, f8)) - length(keep)
    if (dropped > 0)
      say(sprintf("atlas: dropping %d features not present in both objects", dropped))
    cd4 <- subset(cd4, features = keep)
    cd8 <- subset(cd8, features = keep)
  } else {
    say("atlas: feature_join='union' -- genes missing from one object will be ",
        "zero-filled. Make sure that is what you want (see header note 2).")
  }

  # -- 3. merge --------------------------------------------------------------
  say("atlas: merging")
  merged <- merge(cd4, y = cd8,
                  add.cell.ids = c(cfg$atlas$cd4_prefix %||% "CD4",
                                   cfg$atlas$cd8_prefix %||% "CD8"),
                  project = cfg$project$name)

  # Seurat v5 keeps the two inputs as separate layers (counts.1, counts.2).
  # Everything downstream pulls one counts matrix, so fuse them now.
  if (seurat_v5()) {
    merged <- tryCatch(SeuratObject::JoinLayers(merged, assay = assay),
                       error = function(e) { say("atlas: JoinLayers skipped (", conditionMessage(e), ")"); merged })
  }
  DefaultAssay(merged) <- assay

  # -- 4. drop rare states, per resolution ----------------------------------
  minc <- cfg$atlas$min_cells_per_state %||% 0L
  for (res in names(cfg$resolutions)) {
    col <- cfg$resolutions[[res]]$label_col
    tb  <- table(merged@meta.data[[col]])
    bad <- names(tb)[tb < minc]
    if (length(bad))
      say(sprintf("atlas: [%s] %d state(s) below %d cells flagged: %s",
                  res, length(bad), minc, paste(bad, collapse = ", ")))
    merged@meta.data[[paste0(col, "_keep")]] <-
      !merged@meta.data[[col]] %in% bad & !is.na(merged@meta.data[[col]])
  }

  dcol <- cfg$atlas$sample_col %||% ".donor"
  say(sprintf("atlas: merged %d features x %d cells, %d donor group(s)",
              nrow(merged), ncol(merged),
              dplyr::n_distinct(merged@meta.data[[dcol]])))

  dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)
  saveRDS(merged, out)
  say("atlas: cached -> ", out)
  merged
}

# Write lineage + harmonised resolution columns onto one object.
.stamp_labels <- function(obj, map, lineage, sample_col) {
  md <- obj@meta.data
  if (is.null(sample_col)) {
    md$.donor <- paste0(lineage, "_pseudodonor")
  } else if (!sample_col %in% colnames(md)) {
    stop(sprintf("[%s] sample_col '%s' not in meta.data. Available: %s",
                 lineage, sample_col, paste(colnames(md), collapse = ", ")))
  }
  for (res in names(map)) {
    src <- map[[res]]
    if (!src %in% colnames(md))
      stop(sprintf("[%s] label column '%s' (resolution '%s') not in meta.data. Available: %s",
                   lineage, src, res, paste(colnames(md), collapse = ", ")))
    md[[paste0("resolution_", res)]] <- as.character(md[[src]])
  }
  md$lineage <- lineage
  obj@meta.data <- md
  obj
}

#' Pull the pieces the deconvolution runners need, for one resolution, after
#' applying the size controls in atlas$max_cells_per_state and atlas$gene_subset.
#' @return list(counts = sparse genes x cells, meta, states, samples, lib_per_state)
atlas_slice <- function(atlas, cfg, resolution) {
  col  <- cfg$resolutions[[resolution]]$label_col
  if (!col %in% colnames(atlas@meta.data))
    stop("atlas: the cached merge (", cfg$atlas$merged_rds, ") has no '", col,
         "' column -- it was built before resolution '", resolution, "' was added. ",
         "Rebuild it: rerun --stage prepare with --force (or delete that file).")
  keep <- atlas@meta.data[[paste0(col, "_keep")]]
  if (is.null(keep)) keep <- !is.na(atlas@meta.data[[col]])

  meta <- atlas@meta.data[keep, , drop = FALSE]
  meta$state   <- as.character(meta[[col]])
  dcol <- cfg$atlas$sample_col %||% ".donor"
  meta$subject <- as.character(meta[[dcol]])

  # -- stratified cell subsample ------------------------------------------
  mx <- cfg$atlas$max_cells_per_state
  idx <- seq_len(nrow(meta))
  if (!is.null(mx)) {
    set.seed(cfg$project$seed %||% 43L)
    idx <- unlist(lapply(split(idx, meta$state), function(i)
      if (length(i) > mx) sample(i, mx) else i), use.names = FALSE)
    idx <- sort(idx)
    if (length(idx) < nrow(meta))
      say(sprintf("atlas[%s]: subsampled %d -> %d cells (max %d per state)",
                  resolution, nrow(meta), length(idx), mx))
    meta <- meta[idx, , drop = FALSE]
  }

  counts <- get_counts(atlas, assay = cfg$atlas$assay %||% "RNA")[, keep, drop = FALSE]
  if (!is.null(mx)) counts <- counts[, idx, drop = FALSE]

  # Mean library size per state, on the FULL gene set -- this is the mRNA
  # content per cell that converts an mRNA fraction into a cell fraction
  # (see the header of 21_metrics.R). It has to be measured before the gene
  # subset below, or it just reports the depth of the retained markers.
  lib_per_state <- tapply(Matrix::colSums(counts), meta$state, mean)

  # -- gene subset ---------------------------------------------------------
  # "hvg": the n_hvg most variable genes of log-normalised expression
  # (log1p of counts per 10k), computed over the subsampled cells. Independent
  # of every method's own marker selection, so no method is handed another's
  # markers. "none" keeps every gene (memory: see the config note).
  gs <- cfg$atlas$gene_subset %||% list(mode = "none")
  if (identical(gs$mode, "markers"))
    stop("atlas$gene_subset mode 'markers' was removed (it used the simulation's ",
         "own markers); use 'hvg' or 'none'")
  if (identical(gs$mode, "hvg")) {
    n  <- gs$n_hvg %||% 3000
    ls <- Matrix::colSums(counts); ls[ls == 0] <- 1
    ln <- counts %*% Matrix::Diagonal(x = 1e4 / ls)        # stays sparse
    ln@x <- log1p(ln@x)
    v  <- row_vars(ln); names(v) <- rownames(counts)
    sel <- names(sort(v, decreasing = TRUE))[seq_len(min(n, length(v)))]
    say(sprintf("atlas[%s]: %d -> %d genes (top %d HVG)", resolution, nrow(counts),
                length(sel), n))
    counts <- counts[sel, , drop = FALSE]
  } else if (!identical(gs$mode, "none")) {
    stop("atlas$gene_subset$mode must be 'hvg' or 'none', not '", gs$mode, "'")
  }

  list(counts        = counts,
       meta          = meta,
       states        = sort(unique(meta$state)),
       samples       = sort(unique(meta$subject)),
       lib_per_state = lib_per_state)
}
