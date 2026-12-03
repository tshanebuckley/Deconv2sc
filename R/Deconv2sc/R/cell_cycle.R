source("utils.R")

annotate_cell_cycle_states = function(
    seurat_obj,
    G0_genes = NULL,
    filters.file = NA,
    species = "human",
    gname_type = "SYMBOL",
    # below parameters are defaults for ccAFv2
    threshold = 0.5,
    do_sctransform = TRUE,
    # below are UCell parameters
    # w_neg = 0.5,
    chunk.size = 500,
    ncores = 8,
    # file saving options
    path = ".",
    file.name = NA,
    mkdir = FALSE
) {
  
  seurat.obj = seurat_obj
  # potentially filter the seurat object
  # NOTE: this is copy&pasted from utils, clean this up later
  if (!is.na(filters.file)) {
    # load the filters from a yaml file
    filters = yaml::read_yaml(filters.file)
    for(filter in names(filters)) {
      seurat.obj = subset(
        x = seurat.obj,
        subset = !!sym(filter) %in% filters[[filter]]
      )
    }
  }
  
  # default the Q0 gene set
  G0.genes = G0_genes
  if(is.null(G0.genes)) {
    G0.genes = get_quiscence_genes()
  }
  
  # Get the normalized data in log2 scale expected for tricycle
  # We will use this for G0 estimation and tricycle
  log2_data = Seurat::GetAssayData(seurat.obj, assay = "RNA", layer = "data") / log(2)
  sce = Seurat::as.SingleCellExperiment(seurat.obj)
  SummarizedExperiment::assay(sce, "logcounts") = log2_data
  
  #-----------------------------------------------------------------------------
  # Seurat
  #-----------------------------------------------------------------------------
  s_genes = Seurat::cc.genes.updated.2019$s.genes
  g2m_genes = Seurat::cc.genes.updated.2019$g2m.genes
  
  seurat.obj.ccs = Seurat::CellCycleScoring(
    object = seurat.obj,
    s.features = s_genes,
    g2m.features = g2m_genes
  )
  
  # NOTE: this is where our cell cycle state dataframe is initialized
  seurat_cc = seurat.obj.ccs[[]] %>% 
    rownames_to_column("cell") %>% 
    select(
      cell,
      seurat_phase = Phase,
      S.Score,
      G2M.Score
    )
  
  #-----------------------------------------------------------------------------
  # Revelio -> dropped as we would need to train per each cell type individually
  # plus this method is generally close to the Seurat method.
  # Replacing this with ccAFv2
  #-----------------------------------------------------------------------------
  
  # # Revelio requires the raw counts matrix
  # counts = Seurat::GetAssayData(
  #   seurat.obj,
  #   assay = "RNA",
  #   layer = "counts"
  # )
  # 
  # # Use the marker genes supplied with Revelio
  # data(Revelio::revelioTestData_cyclicGenes)
  # 
  # # Create Revelio object
  # revelio = Revelio::createRevelioObject(
  #   rawData = as.matrix(counts),
  #   cyclicGenes = Revelio::revelioTestData_cyclicGenes
  # )
  # 
  # # Assign cell-cycle phases
  # revelio = Revelio::getCellCyclePhaseAssignInformation(
  #   dataList = revelio
  # )
  # 
  # # Extract phase annotations with cell IDs
  # revelio_cc = revelio@cellInfo %>% 
  #   as.data.frame() %>% 
  #   rownames_to_column("cell") %>% 
  #   select(
  #     cell,
  #     revelio_phase = ccPhase
  #   )
  
  #-----------------------------------------------------------------------------
  # tricycle
  #-----------------------------------------------------------------------------
  # Cell cycle state angle
  sce = tricycle::project_cycle_space(
    sce,
    species = species,
    gname = rownames(sce),
    gname.type = gname_type
  )
  sce = tricycle::estimate_cycle_position(sce)
  tricycle_cc = SummarizedExperiment::colData(sce) %>% 
    as.data.frame() %>% 
    rownames_to_column("cell") %>% 
    select(
      cell,
      tricycle_position = tricyclePosition
    ) %>% 
    mutate(
      tricycle_phase = case_when(
        tricycle_position >= 0.5 * pi &
          tricycle_position < pi ~ "S",
        
        tricycle_position >= pi &
          tricycle_position < 1.75 * pi ~ "G2M",
        
        TRUE ~ "G1"
      )
    )
  
  #-----------------------------------------------------------------------------
  # Note from the tricycle documentation from
  # https://github.com/hansenlab/tricycle/blob/master/man/estimate_cycle_position.Rd
  # 
  # The estimated cell cycle position is bound between 0 and 2pi.
  # Note that we strive to get high resolution of cell cycle state, and we think
  # the continuous position is more appropriate when describing the cell cycle.
  # However, to help users understand the position variable, we also note that 
  # users can approximately relate 0.5pi to be the start of S stage, pi to be the
  # start of G2M stage, 1.5pi to be the middle of M stage, and 1.75pi-0.25pi to 
  # be G1/G0 stage.
  # So we will treat these as the following:
  # - (0.5pi - pi] as S
  # - (pi - 1.75pi] as G2M
  # - (1.75pi - 0.5pi] as G1
  #-----------------------------------------------------------------------------
  
  # Schwabe stage - NOTE: removed this, essentially redundant with Revelio
  # will use the cell cycle position determined by the tricycle angle
  # sce = tricycle::estimate_Schwabe_stage(
  #   sce,
  #   exprs_values = "logcounts",
  #   species = species,
  #   gname.type = gname_type
  # )
  
  # small sanity check - takes too long to run on this much data, maybe come back to this later
  
  # theta.v <- sce$tricyclePosition
  # totalumis <- Matrix::colSums(
  #   Seurat::GetAssayData(
  #     seurat.obj, assay = "RNA", layer = "counts"
  #   )
  # )
  # 
  # diagnose.l = tricycle::diagnose_totalumi(
  #   theta.v = theta.v,
  #   totalumis = totalumis,
  #   plot = TRUE
  # )
  # 
  # diagnose.l$fig       # the ggplot diagnostic figure
  # diagnose.l$rsquared  # R² of the loess fit — low value flags a problematic (non-cycling) dataset
  
  #-----------------------------------------------------------------------------
  # ccAFv2
  #-----------------------------------------------------------------------------
  
  seurat.obj.ccAFv2 = ccAFv2::PredictCellCycle(
    seurat_obj = seurat.obj,
    threshold = threshold,
    include_g0 = FALSE,
    do_sctransform = do_sctransform,
    assay = "RNA",
    species = species,
    gene_id = gname_type %>% tolower
  )
  
  ccafv2_cc = seurat.obj.ccAFv2@meta.data %>% 
    rownames_to_column("cell") %>% 
    select(
      cell,
      G1,
      G2.M,
      Late.G1,
      M.Early.G1,
      S,
      S.G2,
      ccAFv2
    ) %>% 
    mutate(
      ccAFv2_3state = case_when(
        ccAFv2 %in% c("G0/G1") ~ "G1",
        ccAFv2 %in% c("S", "S/G2") ~ "S",
        ccAFv2 %in% c("G2/M", "M/Early G1") ~ "G2M",
        TRUE ~ "Unknown"
      )
    )
  
  #-----------------------------------------------------------------------------
  # UCell using the Q0 data from (by default):
  # https://pmc.ncbi.nlm.nih.gov/articles/PMC10204193
  #-----------------------------------------------------------------------------
  
  # G0 estimation
  seurat.obj.ucell = UCell::AddModuleScore_UCell(
    seurat.obj,
    features = G0.genes,
    assay = "RNA",
    slot = "data",
    # w_neg = w_neg,
    name = NULL,
    chunk.size = chunk.size,
    ncores = ncores
  )
  
  # use the median as the cutoff
  threshold = median(seurat.obj.ucell@meta.data$G0_score)
  cat(
    paste0(
      "Using median as threshold for Q0: ", threshold
    )
  )
  ucell_cc = seurat.obj.ucell@meta.data %>% 
    rownames_to_column("cell") %>% 
    select(
      cell,
      G0_score
    ) %>% 
    mutate(G0_like = if_else(
      G0_score >= threshold,
      TRUE,
      FALSE
    ))
  
  
  #-----------------------------------------------------------------------------
  # Consensus algorithm:
  # - if Seurat and ccAFv2 agree -> use this annotation
  # - if they disagree -> use tricycle as the tie-breaker
  # - if all three disagree -> mark as unknown
  # - if G1, use the G0 score to potentially re-annotate as G0
  #-----------------------------------------------------------------------------
  
  # start by merging all of our dataframes
  cell_cycle_state_df = seurat_cc %>% 
    left_join(ccafv2_cc, by = "cell") %>% # this and seurat will be out consensus
    left_join(tricycle_cc, by = "cell") %>% # tricycle will be our tie-breaker
    left_join(ucell_cc, by = "cell") # user for identification of G0 from G1
  
  # run the consensus algorithm
  cell_cycle_state_df = cell_cycle_state_df %>% 
    mutate( # the paired check with tricycle tie-breaker
      cell_cycle_state = if_else(
        seurat_phase == ccAFv2_3state,
        seurat_phase,
        if_else(
          tricycle_phase == seurat_phase,
          seurat_phase,
          if_else(
            tricycle_phase == ccAFv2_3state,
            ccAFv2_3state,
            "Unknown"
          )
        )
      )
    ) %>% 
    mutate( # the UCell identification of G0
      cell_cycle_state = if_else(
        cell_cycle_state == "G1" & G0_like,
        "G0",
        cell_cycle_state
      )
    ) %>% 
    column_to_rownames(var = "cell")
  
  # end by adding our dataframes back into our initial Seurat object
  # ensure we match the ordering of the Seurat object
  cell_cycle_state_df = cell_cycle_state_df[rownames(seurat.obj@meta.data), ]
  # add the metadata
  seurat.obj = Seurat::AddMetaData(
    object = seurat.obj,
    metadata = cell_cycle_state_df
  )
  
  # potentially save the file
  maybe_save_rds(
    path = path,
    file.name = file.name,
    seurat.obj,
    mkdir = mkdir
  )
  
  return(
    seurat.obj
  )
}

get_quiscence_genes = function() {
  quiescence_genes = read.csv(
    "https://github.com/secrierlab/CancerG0Arrest/raw/refs/heads/main/QuiescenceBiomarkers.csv"
  ) %>% as.data.frame() %>% 
    filter(
      Expression == "upregulated"
    )
  # mutate(
  #   Genes = if_else(
  #     Expression == "downregulated",
  #     paste0(Genes, "-"),
  #     paste0(Genes, "+")
  #   )
  # )
  g0_genes = list(
    G0_score = c(
      quiescence_genes$Genes %>% unlist
    )
  )
  return(
    g0_genes
  )
}

# Function from Vincent modified to check at different resolutions
get_resolution_grid <- function(
    object,
    resolutions = c(0.1, 0.2, 0.4, 0.8, 1.2),
    prefix = "state_res.",
    preprocess = TRUE,
    nfeatures = 2000,
    npcs = 30,
    dims = 1:20,
    algorithm = 1,
    seed = 1
) {
  
  # check_dependencies()
  stopifnot(inherits(object, "Seurat"))
  if (any(!is.finite(resolutions)) || any(resolutions <= 0)) {
    stop("resolutions must contain positive finite values.", call. = FALSE)
  }
  
  set.seed(seed)
  if (preprocess) {
    object <- Seurat::NormalizeData(object, verbose = FALSE)
    usable_features <- min(nfeatures, max(10L, nrow(object) - 1L))
    object <- Seurat::FindVariableFeatures(
      object,
      nfeatures = usable_features,
      verbose = FALSE
    )
    object <- Seurat::ScaleData(
      object,
      features = Seurat::VariableFeatures(object),
      verbose = FALSE
    )
    max_pcs <- min(npcs, length(Seurat::VariableFeatures(object)) - 1L, ncol(object) - 1L)
    object <- Seurat::RunPCA(object, npcs = max_pcs, verbose = FALSE)
  }
  
  available_pcs <- ncol(Seurat::Embeddings(object, reduction = "pca"))
  dims <- dims[dims <= available_pcs]
  if (length(dims) < 2L) {
    stop("At least two requested PCA dimensions must be available.", call. = FALSE)
  }
  object <- Seurat::FindNeighbors(object, dims = dims, verbose = FALSE)
  
  for (res in sort(unique(resolutions))) {
    object <- Seurat::FindClusters(
      object,
      resolution = res,
      algorithm = algorithm,
      random.seed = seed,
      verbose = FALSE
    )
    column <- paste0(prefix, resolution_label(res))
    object[[column]] <- as.character(Seurat::Idents(object))
  }
  object
}

resolution_label <- function(x) {
  format(x, scientific = FALSE, trim = TRUE)
}

resolution_columns <- function(object, prefix = "state_res.") {
  columns <- colnames(object[[]])
  selected <- columns[startsWith(columns, prefix)]
  if (!length(selected)) {
    stop("No clustering columns begin with '", prefix, "'.", call. = FALSE)
  }
  
  values <- suppressWarnings(as.numeric(substring(selected, nchar(prefix) + 1L)))
  if (anyNA(values)) {
    stop("Every clustering column suffix must be numeric.", call. = FALSE)
  }
  selected[order(values)]
}

# Function from Vincent to compute tree edges
compute_tree_edges <- function(object, prefix = "state_res.") {
  metadata <- object[[]]
  columns <- resolution_columns(object, prefix)
  if (length(columns) < 2L) stop("At least two resolutions are required.", call. = FALSE)
  rows <- list()
  row_index <- 1L
  
  for (level_index in seq_len(length(columns) - 1L)) {
    parent_column <- columns[level_index]
    child_column <- columns[level_index + 1L]
    parent_resolution <- as.numeric(substring(parent_column, nchar(prefix) + 1L))
    child_resolution <- as.numeric(substring(child_column, nchar(prefix) + 1L))
    counts <- as.data.frame(table(metadata[[parent_column]], metadata[[child_column]]))
    names(counts) <- c("parent_cluster", "child_cluster", "n_cells")
    counts <- counts[counts$n_cells > 0, , drop = FALSE]
    parent_totals <- tapply(counts$n_cells, counts$parent_cluster, sum)
    child_totals <- tapply(counts$n_cells, counts$child_cluster, sum)
    counts$parent_resolution <- parent_resolution
    counts$child_resolution <- child_resolution
    counts$parent_node <- paste0(resolution_label(parent_resolution), "_", counts$parent_cluster)
    counts$child_node <- paste0(resolution_label(child_resolution), "_", counts$child_cluster)
    counts$prop_from_parent <- counts$n_cells / parent_totals[as.character(counts$parent_cluster)]
    counts$prop_into_child <- counts$n_cells / child_totals[as.character(counts$child_cluster)]
    counts$core_edge <- ave(
      counts$prop_into_child,
      counts$child_cluster,
      FUN = function(x) x == max(x)
    )
    rows[[row_index]] <- counts[, c(
      "parent_resolution", "child_resolution", "parent_cluster", "child_cluster",
      "parent_node", "child_node", "n_cells", "prop_from_parent",
      "prop_into_child", "core_edge"
    )]
    row_index <- row_index + 1L
  }
  result <- do.call(rbind, rows)
  rownames(result) <- NULL
  result
}

# Method to resolve the final hierarchy using the calculated edges
# add_resolved_hierarchy_columns()
#
# Uses compute_tree_edges()'s prop_from_parent / prop_into_child / core_edge
# output to resolve a single "core" lineage path per cluster at each
# resolution, then writes those resolved paths back onto the Seurat object
# as new per-cell metadata columns under `new_prefix`.
#
# Because Louvain/Leiden clustering does not guarantee strict nesting across
# resolutions, a cluster's cells can be drawn from more than one coarser
# cluster. `core_edge` marks, per child cluster, the single parent that
# contributed the plurality of its cells. This function walks that
# core_edge chain from the coarsest resolution down to the finest, building
# a lineage string per cluster at each level (e.g. "0_1/0.2_2/0.4_5"), then
# broadcasts it back to every cell.
#
# It also adds a per-transition boolean "consistent_<resolution>" column:
# for each cell, was ITS OWN parent cluster (at the coarser resolution) the
# same one credited as the child cluster's core parent overall? FALSE means
# that particular cell is part of the "off-core" fraction of its cluster --
# i.e. it flowed in from a different, non-dominant parent.
#
# Requires resolution_columns() and compute_tree_edges() from the same
# module (atlas-state hierarchy analysis file) to already be defined.

add_resolved_hierarchy_columns <- function(
    object,
    prefix = "state_res.",
    new_prefix = "depth.",
    edges = NULL,
    path_sep = "/",
    label_with = c("cluster", "node_id")) {
  stopifnot(inherits(object, "Seurat"))
  label_with <- match.arg(label_with)
  if (identical(prefix, new_prefix)) {
    stop("new_prefix must differ from prefix to avoid overwriting the source columns.", call. = FALSE)
  }
  
  columns <- resolution_columns(object, prefix)
  if (length(columns) < 2L) {
    stop("At least two resolutions are required to resolve a hierarchy.", call. = FALSE)
  }
  if (is.null(edges)) {
    edges <- compute_tree_edges(object, prefix = prefix)
  }
  required_cols <- c(
    "parent_resolution", "child_resolution", "parent_cluster",
    "child_cluster", "parent_node", "child_node", "core_edge"
  )
  missing_cols <- setdiff(required_cols, colnames(edges))
  if (length(missing_cols)) {
    stop("edges is missing required columns: ", paste(missing_cols, collapse = ", "), call. = FALSE)
  }
  
  metadata <- object[[]]
  resolutions <- as.numeric(substring(columns, nchar(prefix) + 1L))
  
  # lineage[[column]] : named character vector, cluster label at that
  # resolution -> resolved core lineage path down to that cluster.
  lineage <- list()
  root_column <- columns[1]
  root_labels <- sort(unique(as.character(metadata[[root_column]])))
  root_path <- if (label_with == "node_id") {
    paste0(resolution_label(resolutions[1]), "_", root_labels)
  } else {
    root_labels
  }
  names(root_path) <- root_labels
  lineage[[root_column]] <- root_path
  
  for (level_index in seq_len(length(columns) - 1L)) {
    parent_column <- columns[level_index]
    child_column <- columns[level_index + 1L]
    parent_resolution <- resolutions[level_index]
    child_resolution <- resolutions[level_index + 1L]
    
    level_edges <- edges[
      edges$parent_resolution == parent_resolution &
        edges$child_resolution == child_resolution &
        edges$core_edge,
      ,
      drop = FALSE
    ]
    if (!nrow(level_edges)) {
      stop(
        "No core edges found between ", parent_column, " and ", child_column,
        ". Check that 'edges' was computed with the same prefix and includes core_edge.",
        call. = FALSE
      )
    }
    # Guard against a tie (two parents both hitting the max prop_into_child):
    # keep the first and warn, rather than silently duplicating a child.
    tied <- duplicated(level_edges$child_cluster)
    if (any(tied)) {
      warning(
        "Tied core_edge for child cluster(s) [",
        paste(unique(as.character(level_edges$child_cluster[tied])), collapse = ", "),
        "] between ", parent_column, " and ", child_column,
        "; keeping the first match.",
        call. = FALSE
      )
    }
    level_edges <- level_edges[!tied, , drop = FALSE]
    
    parent_lineage <- lineage[[parent_column]]
    child_labels <- as.character(level_edges$child_cluster)
    parent_labels <- as.character(level_edges$parent_cluster)
    
    resolved_parent_path <- parent_lineage[parent_labels]
    if (anyNA(resolved_parent_path)) {
      orphaned <- child_labels[is.na(resolved_parent_path)]
      stop(
        "Could not resolve a parent lineage for child cluster(s) [",
        paste(unique(orphaned), collapse = ", "), "] in ", child_column,
        ". The parent cluster referenced by core_edge was not found at ", parent_column, ".",
        call. = FALSE
      )
    }
    
    own_label <- if (label_with == "node_id") {
      paste0(resolution_label(child_resolution), "_", child_labels)
    } else {
      child_labels
    }
    child_path <- paste(resolved_parent_path, own_label, sep = path_sep)
    names(child_path) <- child_labels
    
    # A child cluster with no core_edge row at all (edges table filtered/sparse)
    # becomes its own lineage root rather than erroring the whole run.
    all_child_labels <- sort(unique(as.character(metadata[[child_column]])))
    missing_children <- setdiff(all_child_labels, names(child_path))
    if (length(missing_children)) {
      fallback_label <- if (label_with == "node_id") {
        paste0(resolution_label(child_resolution), "_", missing_children)
      } else {
        missing_children
      }
      names(fallback_label) <- missing_children
      child_path <- c(child_path, fallback_label)
      warning(
        "Cluster(s) [", paste(missing_children, collapse = ", "), "] in ", child_column,
        " had no core_edge parent; treated as new lineage roots.",
        call. = FALSE
      )
    }
    
    lineage[[child_column]] <- child_path
  }
  
  # Write one resolved-lineage column per resolution.
  for (level_index in seq_along(columns)) {
    column <- columns[level_index]
    resolution <- resolutions[level_index]
    target_column <- paste0(new_prefix, resolution_label(resolution))
    object[[target_column]] <- unname(lineage[[column]][as.character(metadata[[column]])])
  }
  
  # Per-cell consistency flag per transition: did this cell's own parent
  # cluster match the child cluster's resolved core parent?
  for (level_index in seq_len(length(columns) - 1L)) {
    parent_column <- columns[level_index]
    child_column <- columns[level_index + 1L]
    child_resolution <- resolutions[level_index + 1L]
    
    level_edges <- edges[
      edges$parent_resolution == resolutions[level_index] &
        edges$child_resolution == child_resolution &
        edges$core_edge,
      ,
      drop = FALSE
    ]
    level_edges <- level_edges[!duplicated(level_edges$child_cluster), , drop = FALSE]
    core_parent_of_child <- stats::setNames(
      as.character(level_edges$parent_cluster),
      as.character(level_edges$child_cluster)
    )
    
    consistent_column <- paste0(new_prefix, "consistent_", resolution_label(child_resolution))
    actual_parent <- as.character(metadata[[parent_column]])
    actual_child <- as.character(metadata[[child_column]])
    expected_parent <- core_parent_of_child[actual_child]
    object[[consistent_column]] <- actual_parent == unname(expected_parent)
  }
  
  object
}

normalized_entropy <- function(x, levels) {
  x <- as.character(x)
  x <- x[!is.na(x) & x %in% levels]
  if (!length(x) || length(levels) < 2L) return(NA_real_)
  probabilities <- as.numeric(table(factor(x, levels = levels))) / length(x)
  probabilities <- probabilities[probabilities > 0]
  -sum(probabilities * log(probabilities)) / log(length(levels))
}

cycle_entropy <- function(x) {
  levels <- getOption("atlas_state.phase_levels", c("G0", "G1", "S", "G2M"))
  normalized_entropy(x, levels)
}

compute_split_cycle_properties <- function(
    object,
    prefix = "state_res.",
    cycle_col = "cycle_status",
    phase_levels = attr(object, "atlas_state_phase_levels"),
    stratify_cols = character(),
    n_permutations = 200,
    seed = 1) {
  metadata <- object[[]]
  columns <- resolution_columns(object, prefix)
  if (is.null(phase_levels)) phase_levels <- sort(unique(metadata[[cycle_col]]))
  missing_strata <- setdiff(stratify_cols, colnames(metadata))
  if (length(missing_strata)) {
    stop("Missing stratification columns: ", paste(missing_strata, collapse = ", "), call. = FALSE)
  }
  set.seed(seed)
  rows <- list()
  row_index <- 1L
  
  for (level_index in seq_len(length(columns) - 1L)) {
    parent_column <- columns[level_index]
    child_column <- columns[level_index + 1L]
    parent_resolution <- as.numeric(substring(parent_column, nchar(prefix) + 1L))
    child_resolution <- as.numeric(substring(child_column, nchar(prefix) + 1L))
    
    for (parent in sort(unique(as.character(metadata[[parent_column]])))) {
      selected <- which(as.character(metadata[[parent_column]]) == parent)
      child <- as.character(metadata[[child_column]][selected])
      phase <- as.character(metadata[[cycle_col]][selected])
      child_count <- length(unique(child))
      observed <- cycle_split_association(child, phase, phase_levels)
      
      strata <- NULL
      if (length(stratify_cols)) {
        strata <- interaction(metadata[selected, stratify_cols, drop = FALSE], drop = TRUE)
      }
      null <- numeric(n_permutations)
      if (n_permutations > 0L && child_count > 1L) {
        for (permutation in seq_len(n_permutations)) {
          permuted <- stratified_permutation(child, strata)
          null[permutation] <- cycle_split_association(permuted, phase, phase_levels)
        }
      }
      
      null_mean <- if (length(null)) mean(null) else 0
      null_q95 <- if (length(null)) as.numeric(stats::quantile(null, 0.95, names = FALSE)) else 0
      denominator <- null_q95 - null_mean
      adjusted <- if (child_count < 2L) {
        0
      } else if (denominator > .Machine$double.eps) {
        max(0, min(1, (observed - null_mean) / denominator))
      } else {
        as.numeric(observed > null_mean)
      }
      permutation_p <- if (length(null)) {
        (1 + sum(null >= observed)) / (1 + length(null))
      } else {
        NA_real_
      }
      
      rows[[row_index]] <- data.frame(
        parent_resolution = parent_resolution,
        child_resolution = child_resolution,
        parent_cluster = parent,
        parent_node = paste0(resolution_label(parent_resolution), "_", parent),
        n_cells = length(selected),
        n_children = child_count,
        cycle_association_observed = observed,
        cycle_association_null_mean = null_mean,
        cycle_association_null_q95 = null_q95,
        cycle_association_adjusted = adjusted,
        cycle_association_p = permutation_p,
        stringsAsFactors = FALSE
      )
      row_index <- row_index + 1L
    }
  }
  result <- do.call(rbind, rows)
  rownames(result) <- NULL
  result
}

cycle_split_association <- function(child, phase, phase_levels) {
  keep <- !is.na(child) & !is.na(phase) & phase %in% phase_levels
  child <- as.character(child[keep])
  phase <- as.character(phase[keep])
  if (!length(child) || length(unique(child)) < 2L) return(0)
  parent_distribution <- as.numeric(table(factor(phase, levels = phase_levels)))
  total <- length(phase)
  score <- 0
  for (label in unique(child)) {
    selected <- child == label
    child_distribution <- as.numeric(table(factor(phase[selected], levels = phase_levels)))
    score <- score + sum(selected) / total * js_divergence(child_distribution, parent_distribution)
  }
  score
}

# Vincent's method to compute node properties
compute_node_properties <- function(
    object,
    prefix = "state_res.",
    cycle_col = "cycle_status",
    phase_levels = attr(object, "atlas_state_phase_levels"),
    signature_cols = attr(object, "atlas_state_signature_columns"),
    donor_col = NULL,
    condition_col = NULL) {
  metadata <- object[[]]
  clustering_columns <- resolution_columns(object, prefix)
  if (is.null(phase_levels)) phase_levels <- sort(unique(metadata[[cycle_col]]))
  if (!cycle_col %in% colnames(metadata)) {
    stop("cycle_col was not found in Seurat metadata.", call. = FALSE)
  }
  signature_cols <- signature_cols[signature_cols %in% colnames(metadata)]
  
  rows <- list()
  row_index <- 1L
  for (column in clustering_columns) {
    resolution <- as.numeric(substring(column, nchar(prefix) + 1L))
    labels <- as.character(metadata[[column]])
    for (cluster in sort(unique(labels))) {
      selected <- which(labels == cluster)
      phases <- metadata[[cycle_col]][selected]
      phase_counts <- table(factor(phases, levels = phase_levels))
      valid_phase_n <- sum(phase_counts)
      
      row <- list(
        resolution = resolution,
        cluster = cluster,
        node_id = paste0(resolution_label(resolution), "_", cluster),
        n_cells = length(selected),
        n_phase_scored = valid_phase_n,
        cycle_entropy = normalized_entropy(phases, phase_levels),
        cycle_dominance = if (valid_phase_n) max(phase_counts) / valid_phase_n else NA_real_
      )
      for (phase_index in seq_along(phase_levels)) {
        key <- paste0("phase_prop_", make.names(phase_levels[phase_index]))
        row[[key]] <- if (valid_phase_n) phase_counts[phase_index] / valid_phase_n else NA_real_
      }
      if (!is.null(donor_col) && donor_col %in% colnames(metadata)) {
        donors <- metadata[[donor_col]][selected]
        row$n_donors <- length(unique(donors[!is.na(donors)]))
        row$donor_entropy <- normalized_entropy(donors, sort(unique(metadata[[donor_col]])))
      }
      if (!is.null(condition_col) && condition_col %in% colnames(metadata)) {
        conditions <- metadata[[condition_col]][selected]
        row$n_conditions <- length(unique(conditions[!is.na(conditions)]))
      }
      for (signature in signature_cols) {
        values <- metadata[[signature]][selected]
        row[[paste0(signature, "_mean")]] <- mean(values, na.rm = TRUE)
        row[[paste0(signature, "_median")]] <- stats::median(values, na.rm = TRUE)
        row[[paste0(signature, "_sd")]] <- stats::sd(values, na.rm = TRUE)
      }
      rows[[row_index]] <- as.data.frame(row, check.names = FALSE)
      row_index <- row_index + 1L
    }
  }
  result <- do.call(rbind, rows)
  rownames(result) <- NULL
  result
}

js_divergence <- function(p, q) {
  p <- p / sum(p)
  q <- q / sum(q)
  midpoint <- (p + q) / 2
  kl <- function(a, b) {
    keep <- a > 0
    sum(a[keep] * log(a[keep] / b[keep]))
  }
  (kl(p, midpoint) + kl(q, midpoint)) / (2 * log(2))
}

stratified_permutation <- function(values, strata = NULL) {
  if (is.null(strata)) return(sample(values, replace = FALSE))
  output <- values
  groups <- split(seq_along(values), strata, drop = TRUE)
  for (indices in groups) output[indices] <- sample(values[indices], replace = FALSE)
  output
}

plot_clustree_property <- function(
    object,
    property,
    prefix = "state_res.",
    aggregation = "mean",
    output_file = NULL,
    title = property,
    legend_title = property,
    width = 11,
    height = 8) {
  check_dependencies()
  plot <- clustree::clustree(
    object,
    prefix = prefix,
    node_colour = property,
    node_colour_aggr = aggregation,
    node_size = "size",
    layout = "sugiyama"
  ) +
    # clustree 0.5.1 stores the edge-colour guide as a character value;
    # ggplot2 >= 4 requires an explicit guide object.
    ggraph::scale_edge_colour_continuous(guide = ggraph::guide_edge_colourbar()) +
    ggplot2::labs(title = title, colour = legend_title)
  
  if (!is.null(output_file)) {
    ggplot2::ggsave(output_file, plot, width = width, height = height, dpi = 180)
  }
  plot
}

# All values of cell_cycle_state that annotate_cell_cycle_states() can produce
cell_cycle_state_levels <- function() c("G0", "G1", "S", "G2M", "Unknown")

# Per-node counts of each possible cell cycle state
compute_node_cycle_counts <- function(
    object,
    prefix = "state_res.",
    cycle_col = "cycle_status",
    state_levels = cell_cycle_state_levels()) {
  metadata <- object[[]]
  if (!cycle_col %in% colnames(metadata)) {
    stop("cycle_col was not found in Seurat metadata.", call. = FALSE)
  }
  clustering_columns <- resolution_columns(object, prefix)
  states <- as.character(metadata[[cycle_col]])
  
  rows <- list()
  row_index <- 1L
  for (column in clustering_columns) {
    resolution <- as.numeric(substring(column, nchar(prefix) + 1L))
    labels <- as.character(metadata[[column]])
    for (cluster in sort(unique(labels))) {
      selected <- labels == cluster
      node_states <- states[selected]
      counts <- table(factor(node_states, levels = state_levels))
      
      row <- list(
        resolution = resolution,
        cluster = cluster,
        node_id = paste0(resolution_label(resolution), "_", cluster),
        n_cells = sum(selected)
      )
      for (i in seq_along(state_levels)) {
        row[[paste0("n_", make.names(state_levels[i]))]] <- as.integer(counts[i])
      }
      # sanity check: anything NA or outside the expected levels
      row$n_other <- sum(is.na(node_states) | !node_states %in% state_levels)
      
      rows[[row_index]] <- as.data.frame(row, check.names = FALSE)
      row_index <- row_index + 1L
    }
  }
  result <- do.call(rbind, rows)
  rownames(result) <- NULL
  result
}

# Per-node counts of every value in an arbitrary metadata column.
# Count columns are named exactly after the values found in `count_col`.
# If `levels` is NULL, they are pulled from the data: factor levels if the
# column is a factor (keeping their order), otherwise sorted unique values.
compute_node_metadata_counts <- function(
    object,
    count_col,
    prefix = "state_res.",
    levels = NULL) {
  metadata <- object[[]]
  if (!count_col %in% colnames(metadata)) {
    stop("count_col '", count_col, "' was not found in Seurat metadata.", call. = FALSE)
  }
  
  raw_values <- metadata[[count_col]]
  if (is.null(levels)) {
    levels <- if (is.factor(raw_values)) {
      levels(raw_values)
    } else {
      sort(unique(raw_values[!is.na(raw_values)]))
    }
  }
  count_levels <- as.character(levels)
  count_levels <- count_levels[!is.na(count_levels) & count_levels != ""]
  values <- as.character(raw_values)
  
  fixed_cols <- c("resolution", "cluster", "node_id", "n_cells", "n_missing")
  clash <- intersect(count_levels, fixed_cols)
  if (length(clash)) {
    stop(
      "Value(s) in '", count_col, "' collide with output column names: ",
      paste(clash, collapse = ", "), call. = FALSE
    )
  }
  if (anyDuplicated(count_levels)) {
    stop("Duplicate levels supplied for '", count_col, "'.", call. = FALSE)
  }
  
  clustering_columns <- resolution_columns(object, prefix)
  node_info <- list()
  count_mats <- list()
  for (column in clustering_columns) {
    resolution <- as.numeric(substring(column, nchar(prefix) + 1L))
    labels <- as.character(metadata[[column]])
    clusters <- sort(unique(labels))
    
    tab <- table(
      factor(labels, levels = clusters),
      factor(values, levels = count_levels)
    )
    count_mats[[column]] <- matrix(
      as.integer(tab),
      nrow = length(clusters),
      ncol = length(count_levels)
    )
    node_info[[column]] <- data.frame(
      resolution = resolution,
      cluster = clusters,
      node_id = paste0(resolution_label(resolution), "_", clusters),
      n_cells = as.integer(table(factor(labels, levels = clusters))),
      stringsAsFactors = FALSE
    )
  }
  
  result <- do.call(rbind, node_info)
  counts <- do.call(rbind, count_mats)
  # assign one at a time so names are kept verbatim (no make.names mangling)
  for (i in seq_along(count_levels)) {
    result[[count_levels[i]]] <- counts[, i]
  }
  # cells that are NA/empty or outside the supplied levels
  result$n_missing <- result$n_cells - as.integer(rowSums(counts))
  rownames(result) <- NULL
  attr(result, "count_columns") <- count_levels
  result
}

# Writes <count_col>_counts.csv and <count_col>_count_columns.csv
export_node_metadata_counts <- function(
    object,
    count_col,
    output_dir,
    prefix = "state_res.",
    levels = NULL) {
  counts <- compute_node_metadata_counts(
    object,
    count_col = count_col,
    prefix = prefix,
    levels = levels
  )
  file_stub <- gsub("[^A-Za-z0-9_.-]+", "_", count_col)
  utils::write.csv(
    counts,
    file.path(output_dir, paste0(file_stub, "_counts.csv")),
    row.names = FALSE
  )
  utils::write.csv(
    data.frame(count_column = attr(counts, "count_columns"), stringsAsFactors = FALSE),
    file.path(output_dir, paste0(file_stub, "_count_columns.csv")),
    row.names = FALSE
  )
  invisible(counts)
}

# Vincent's method to analyze the data
analyze_state_hierarchy <- function(
    object,
    output_dir,
    prefix = "state_res.",
    cycle_col = "cycle_status",
    count_cols = character(),
    phase_levels = attr(object, "atlas_state_phase_levels"),
    signature_cols = attr(object, "atlas_state_signature_columns"),
    donor_col = NULL,
    condition_col = NULL,
    stratify_cols = character(),
    n_permutations = 200,
    seed = 1,
    cycle_count_levels = cell_cycle_state_levels(),
    make_plots = TRUE) {
  check_dependencies()
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  if (is.null(phase_levels)) phase_levels <- sort(unique(object[[cycle_col, drop = TRUE]]))
  
  nodes <- compute_node_properties(
    object,
    prefix = prefix,
    cycle_col = cycle_col,
    phase_levels = phase_levels,
    signature_cols = signature_cols,
    donor_col = donor_col,
    condition_col = condition_col
  )
  edges <- compute_tree_edges(object, prefix = prefix)
  splits <- compute_split_cycle_properties(
    object,
    prefix = prefix,
    cycle_col = cycle_col,
    phase_levels = phase_levels,
    stratify_cols = stratify_cols,
    n_permutations = n_permutations,
    seed = seed
  )
  
  cycle_counts <- compute_node_cycle_counts(
    object,
    prefix = prefix,
    cycle_col = cycle_col,
    state_levels = cycle_count_levels
  )
  
  metadata_counts <- list()
  for (count_col in count_cols) {
    metadata_counts[[count_col]] <- export_node_metadata_counts(
      object,
      count_col = count_col,
      output_dir = output_dir,
      prefix = prefix
    )
  }
  
  utils::write.csv(nodes, file.path(output_dir, "node_properties.csv"), row.names = FALSE)
  utils::write.csv(edges, file.path(output_dir, "tree_edges.csv"), row.names = FALSE)
  utils::write.csv(splits, file.path(output_dir, "split_cycle_properties.csv"), row.names = FALSE)
  utils::write.csv(cycle_counts, file.path(output_dir, "node_cycle_state_counts.csv"), row.names = FALSE)
  
  plots <- list()
  if (make_plots) {
    old_options <- options("atlas_state.phase_levels" = phase_levels)
    on.exit(options(old_options), add = TRUE)
    
    plots$cycle_entropy <- plot_clustree_property(
      object,
      property = cycle_col,
      prefix = prefix,
      aggregation = "cycle_entropy",
      output_file = file.path(output_dir, "clustree_cycle_entropy.png"),
      title = "Cell-cycle diversity across state subdivisions",
      legend_title = "Normalized cycle entropy"
    )
    for (phase in phase_levels) {
      property <- paste0("cycle_prop_", make.names(phase))
      if (property %in% colnames(object[[]])) {
        plots[[property]] <- plot_clustree_property(
          object,
          property = property,
          prefix = prefix,
          aggregation = "mean",
          output_file = file.path(output_dir, paste0("clustree_", property, ".png")),
          title = paste0(phase, " proportion across state subdivisions"),
          legend_title = paste0(phase, " proportion")
        )
      }
    }
    for (property in signature_cols) {
      if (property %in% colnames(object[[]])) {
        plots[[property]] <- plot_clustree_property(
          object,
          property = property,
          prefix = prefix,
          aggregation = "mean",
          output_file = file.path(output_dir, paste0("clustree_", property, ".png")),
          title = paste0(property, " across state subdivisions"),
          legend_title = property
        )
      }
    }
  }
  
  invisible(
    list(
      object = object,
      nodes = nodes,
      edges = edges,
      splits = splits,
      cycle_counts = cycle_counts,
      plots = plots
    )
  )
}

# Run's Vincent's method across our cell state data using default params
run_resolution_grid_annotations = function() {
  # CD4
  cd4 = readRDS("data/raw/tumor_data/CD4/CD4_d2_with_cell_states.rds")
  cd4 = get_resolution_grid(cd4)
  edges = compute_tree_edges(cd4, prefix = "state_res.")
  cd4 = add_resolved_hierarchy_columns(
    cd4,
    prefix     = "state_res.",
    new_prefix = "state_core.",
    edges      = edges
  )
  # save the output
  analyze_state_hierarchy(
    cd4,
    cycle_col = "cell_cycle_state",
    count_cols = c("depth1_label"),
    output_dir = "data/raw/tumor_data/CD4"
  )
  # CD8
  cd8 = readRDS("data/raw/tumor_data/CD8/CD8_d2_with_cell_states.rds")
  cd8 = get_resolution_grid(cd8)
  edges = compute_tree_edges(cd8, prefix = "state_res.")
  cd8 = add_resolved_hierarchy_columns(
    cd8,
    prefix     = "state_res.",
    new_prefix = "state_core.",
    edges      = edges
  )
  # save the output
  analyze_state_hierarchy(
    cd8,
    cycle_col = "cell_cycle_state",
    count_cols = c("depth1_label"),
    output_dir = "data/raw/tumor_data/CD8"
  )
}

# function made for now to run the cell cycle state annotation
# NOTE: currently in this file, but should be moved to paper-specific repo
run_cell_cycle_state_annotation = function() {
  # CD4
  cd4 = readRDS("data/raw/TCM_depth2/CD4_with_depth2.rds")
  annotate_cell_cycle_states(
    cd4,
    filters.file = "data/params/tumors.yaml",
    # file saving options
    path = "data/raw/tumor_data/CD4",
    file.name = "CD4_d2_with_cell_states.rds",
    mkdir = TRUE
  )
  # CD8
  cd8 = readRDS("data/raw/TCM_depth2/CD8_with_depth2.rds")
  annotate_cell_cycle_states(
    cd8,
    filters.file = "data/params/tumors.yaml",
    # file saving options
    path = "data/raw/tumor_data/CD8",
    file.name = "CD8_d2_with_cell_states.rds",
    mkdir = TRUE
  )
}

generate_tumor_cell_state_umaps = function() {
  w = 12
  w2 = 20
  h = 10
  d = 300
  cd4 = readRDS("data/raw/tumor_data/CD4/CD4_d2_with_cell_states.rds")
  cd8 = readRDS("data/raw/tumor_data/CD8/CD8_d2_with_cell_states.rds")
  # CD4
  cd4.1 = Seurat::DimPlot(
    cd4,
    reduction = "umap",
    group.by = "depth1_label"
  ) + ggtitle("CD4: Depth 1")
  cd4.2 = Seurat::DimPlot(
    cd4,
    reduction = "umap",
    group.by = "depth2_label"
  ) + ggtitle("CD4: Depth 2")
  cd4.cc = Seurat::DimPlot(
    cd4,
    reduction = "umap",
    group.by = "cell_cycle_state"
  ) + ggtitle("CD4: Cell Cycle")
  ggsave("data/raw/tumor_data/CD4/umap_d1.png", plot = cd4.1, width = w, height = h, dpi = d)
  ggsave("data/raw/tumor_data/CD4/umap_d2.png", plot = cd4.2, width = w2, height = h, dpi = d)
  ggsave("data/raw/tumor_data/CD4/umap_cc.png", plot = cd4.cc, width = w, height = h, dpi = d)
  # CD8
  cd8.1 = Seurat::DimPlot(
    cd8,
    reduction = "umap",
    group.by = "depth1_label"
  ) + ggtitle("CD8: Depth 1")
  cd8.2 = Seurat::DimPlot(
    cd8,
    reduction = "umap",
    group.by = "depth2_label"
  ) + ggtitle("CD8: Depth 2")
  cd8.cc = Seurat::DimPlot(
    cd8,
    reduction = "umap",
    group.by = "cell_cycle_state"
  ) + ggtitle("CD8: Cell Cycle")
  ggsave("data/raw/tumor_data/CD8/umap_d1.png", plot = cd8.1, width = w, height = h, dpi = d)
  ggsave("data/raw/tumor_data/CD8/umap_d2.png", plot = cd8.2, width = w2, height = h, dpi = d)
  ggsave("data/raw/tumor_data/CD8/umap_cc.png", plot = cd8.cc, width = w, height = h, dpi = d)
}
