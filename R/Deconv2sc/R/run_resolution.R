# Runs the full state-hierarchy workflow for CD4 and CD8, starting from a
# Seurat object with an RNA assay holding raw counts and log-normalised data
# (NormalizeData() already run) and a "depth1_label" cell type column.
# Normalisation is the only step assumed done. Assumes the tidyverse is loaded.
#
# Per lineage:
#   1. metadata     (cached) load + filter to context (filters_file), join
#                   layers, check normalisation, cell cycle state,
#                   clustering at several resolutions, core lineage columns
#                   -> object_with_metadata.rds
#   2. markers      (cached) cellGeometry::cellMarkers() on raw counts, one
#                   subclass per depth1_label (bulk genes: updateMarkers() later)
#                   -> cellMarkers.rds; then marker_pipeline(): trim co-expressed
#                   genes, drop weak signatures, save heatmaps (denoised mean
#                   expression, as deconvolute() uses) -> cellMarkers_deconv.rds
#                   whose gene set is exactly the final markers
#   3. node table   default_node_metrics(): phase summary, cell cycle state
#                   counts, depth1 counts, splits, module score mean/sum per
#                   depth1 cell type -> node_table.csv; tree_edges.csv
#
# Cached steps are only re-run when their file is missing, the cached object
# lacks the expected metadata or was built with different filters, or
# force = TRUE.
#
# Replaces run_resolution_grid_annotations() and
# run_cell_cycle_state_annotation() from the original file.

library(cellGeometry)

source("utils.R")              # maybe_save_rds()
source("cell_cycle.R")         # annotate_cell_cycle_states(), get_quiscence_genes()
source("markers.R")    # cellGeometry marker selection
source("resolution.R")    # hierarchy helpers, metrics and pipeline


# ---- settings ------------------------------------------------------------------

label_col      <- "depth1_label"
cycle_col      <- "cell_cycle_state"   # created by annotate_cell_cycle_states()
donor_col      <- "donor_id"           # set to your donor column, or NULL
condition_col  <- "condition"          # set to your condition column, or NULL
count_cols     <- c("depth1_label", "batch")
prefix         <- "state_res."         # clustering columns
lineage_prefix <- "state_core."        # resolved lineage columns
cores          <- 8
force          <- FALSE                # TRUE re-runs the cached steps


# ---- cached step 1: metadata ---------------------------------------------------

# Read the input (path or Seurat object) and subset it to the context defined in
# filters_file: a YAML file of metadata column -> allowed values, e.g.
#   tissue: [tumor]
#   sample_type: [primary]
load_seurat_object <- function(seurat_rds, filters_file = NA) {
  object <- seurat_rds
  if (!inherits(object, "Seurat")) {
    object <- readRDS(seurat_rds)
  }
  if (!is.na(filters_file)) {
    filters <- yaml::read_yaml(filters_file)
    for (filter in names(filters)) {
      object <- subset(
        x = object,
        subset = !!rlang::sym(filter) %in% filters[[filter]]
      )
    }
    message("Filtered to ", ncol(object), " cells using ", filters_file)
  }
  object
}

# Filters as stored on the cached object, to detect a changed context
read_filters <- function(filters_file) {
  if (is.na(filters_file)) list() else yaml::read_yaml(filters_file)
}

# Checks the input and joins split layers. Normalisation is NOT re-run: the
# data layer must already hold NormalizeData() output (natural-log of
# counts per 10k + 1).
prepare_object <- function(object, label_col) {
  stopifnot(inherits(object, "Seurat"))
  if (!"RNA" %in% Seurat::Assays(object)) {
    stop("The object needs an 'RNA' assay.", call. = FALSE)
  }
  if (!label_col %in% colnames(object[[]])) {
    stop("Label column '", label_col, "' was not found in the metadata.", call. = FALSE)
  }
  Seurat::DefaultAssay(object) <- "RNA"
  
  # Seurat v5 can split layers per sample (counts.1, data.1, ...); join them
  rna_layers <- SeuratObject::Layers(object[["RNA"]])
  if (sum(startsWith(rna_layers, "counts")) > 1 || sum(startsWith(rna_layers, "data")) > 1) {
    object[["RNA"]] <- SeuratObject::JoinLayers(object[["RNA"]])
  }
  
  # raw counts are needed for cellMarkers(); data must be log-normalised
  if (!"counts" %in% SeuratObject::Layers(object[["RNA"]])) {
    stop("The RNA assay has no 'counts' layer with raw counts.", call. = FALSE)
  }
  if (!"data" %in% SeuratObject::Layers(object[["RNA"]])) {
    stop("The RNA assay has no 'data' layer; run NormalizeData() first.", call. = FALSE)
  }
  data_layer <- SeuratObject::LayerData(object, assay = "RNA", layer = "data")
  max_value  <- if (inherits(data_layer, "dgCMatrix")) max(data_layer@x) else max(data_layer)
  if (max_value > 20) {
    stop("The 'data' layer has values up to ", round(max_value),
         ", which looks like raw counts, not log-normalised data.", call. = FALSE)
  }
  
  # cells without a label can't be used for markers or label counts
  unlabelled <- is.na(object[[label_col, drop = TRUE]])
  if (any(unlabelled)) {
    message("Dropping ", sum(unlabelled), " cells with no ", label_col)
    object <- object[, !unlabelled]
  }
  object
}

# TRUE if a cached object carries every column the pipeline needs and was
# built with the same filters
has_metadata <- function(object, filters) {
  md <- colnames(object[[]])
  all(c(label_col, cycle_col) %in% md) &&
    sum(startsWith(md, prefix)) >= 2 &&
    any(startsWith(md, lineage_prefix)) &&
    identical(object@misc$state_filters, filters)
}

# Returns list(object, regenerated): regenerated = TRUE when computed this run
build_or_load_object <- function(rds_in, cache_file, filters_file, force) {
  filters <- read_filters(filters_file)
  if (!force && file.exists(cache_file)) {
    object <- readRDS(cache_file)
    if (has_metadata(object, filters)) {
      message("Using cached object: ", cache_file)
      return(list(object = object, regenerated = FALSE))
    }
    message("Cached object is missing metadata or used different filters; ",
            "regenerating: ", cache_file)
  }
  
  # filter to the context first, so every later step (normalisation checks,
  # cell cycle, clustering, cellMarkers) sees the same cells
  object <- load_seurat_object(rds_in, filters_file)
  object <- prepare_object(object, label_col)
  object@misc$state_filters <- filters
  
  # cell cycle state (G0 / G1 / S / G2M / Unknown); already filtered above
  object <- annotate_cell_cycle_states(object, filters.file = NA,
                                       ncores = cores)
  
  # clustering at several resolutions (on the existing normalised data) +
  # resolved lineage columns
  object <- get_resolution_grid(object, prefix = prefix, normalize = FALSE)
  object <- add_resolved_hierarchy_columns(object, prefix = prefix,
                                           new_prefix = lineage_prefix)
  
  saveRDS(object, cache_file)
  message("Saved object with metadata: ", cache_file)
  list(object = object, regenerated = TRUE)
}


# ---- cached step 2: cellMarkers --------------------------------------------------

# Rebuilt whenever the object was regenerated, since its cells may differ
build_or_load_markers <- function(object, cache_file, force) {
  if (!force && file.exists(cache_file)) {
    message("Using cached cellMarkers: ", cache_file)
    return(readRDS(cache_file))
  }
  # Raw counts, as cellGeometry intends for deconvolution: the signature is
  # mean log2(counts + 1) per cell type, comparable with raw bulk counts in
  # deconvolute(). Restrict to bulk genes later with
  # updateMarkers(mk, bulkdata = bulk_counts).
  counts <- SeuratObject::LayerData(object, assay = "RNA", layer = "counts")
  mk <- cellMarkers(scdata   = counts,
                    subclass = object[[label_col, drop = TRUE]],
                    cores    = cores)
  saveRDS(mk, cache_file)
  message("Saved cellMarkers: ", cache_file)
  mk
}


# ---- one lineage -----------------------------------------------------------------

run_state_hierarchy <- function(rds_in, output_dir, filters_file = NA,
                                force = FALSE) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  
  # 1. metadata (cached)
  obj <- build_or_load_object(
    rds_in, file.path(output_dir, "object_with_metadata.rds"),
    filters_file, force)
  object <- obj$object
  
  # 2. markers (cellMarkers cached; selection is quick and always re-run)
  mk <- build_or_load_markers(
    object, file.path(output_dir, "cellMarkers.rds"),
    force = force || obj$regenerated)
  # heatmaps show the denoised mean log2 expression that deconvolute() uses
  # (use_filter = TRUE, scale = "none"); use_filter = FALSE shows the raw
  # co-expression the trimming scored on
  markers <- marker_pipeline(mk, out_dir = file.path(output_dir, "markers"),
                             prefix = "markers", use_filter = TRUE)
  utils::write.csv(stack(markers$markers)[, c("ind", "values")],
                   file.path(output_dir, "markers", "marker_genes.csv"),
                   row.names = FALSE)
  
  # deconvolution signature: gene set = exactly the final marker list.
  # Later: mk_deconv <- updateMarkers(mk_deconv, bulkdata = bulk_counts)
  #        fit <- deconvolute(mk_deconv, bulk_counts)
  saveRDS(markers$mk_deconv, file.path(output_dir, "cellMarkers_deconv.rds"))
  
  # 3. node table: phase summary, cell cycle state counts (n_G0 ... n_other),
  #    depth1 counts, splits, ModuleScore_mean_<cell type>,
  #    ModuleScore_sum_<cell type>
  metrics <- default_node_metrics(object,
                                  count_cols          = count_cols,
                                  cycle_col           = cycle_col,
                                  donor_col           = donor_col,
                                  condition_col       = condition_col,
                                  markers             = markers$markers,
                                  module_score_method = "ucell",
                                  module_score_args   = list(ncores = cores))
  nodes <- analyze_state_hierarchy(object,
                                   metrics    = metrics,
                                   output_dir = output_dir,
                                   file       = "node_table.csv",
                                   prefix     = prefix,
                                   base_col   = label_col)
  
  # tree edges are cheap, so always recomputed from the (cached) object
  edges <- compute_tree_edges(object, prefix = prefix, base_col = label_col)
  utils::write.csv(edges, file.path(output_dir, "tree_edges.csv"), row.names = FALSE)
  
  message("Wrote ", attr(nodes, "file"), " (", nrow(nodes), " nodes, ",
          ncol(nodes), " columns)")
  invisible(list(object = object, nodes = nodes, edges = edges,
                 markers = markers, mk = mk, mk_deconv = markers$mk_deconv))
}


# ---- run ----------------------------------------------------------------------------

setwd("../../../../Thesis_Notes/test_deconv")
# setwd("../../Deconv2sc/R/Deconv2sc/R/")

cd4 <- run_state_hierarchy(
  rds_in       = "data/raw/TCM_depth2/CD4_with_depth2.rds",
  output_dir   = "data/raw/tumor_data/CD4",
  filters_file = "data/params/tumors.yaml",
  force        = force
)

# cd8 <- run_state_hierarchy(
#   rds_in       = "data/raw/TCM_depth2/CD8_with_depth2.rds",
#   output_dir   = "data/raw/tumor_data/CD8",
#   filters_file = "data/params/tumors.yaml",
#   force        = force
# )