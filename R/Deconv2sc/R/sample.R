# ============================================================
# Synthetic Cell Population Reconstruction
# ============================================================
#
# Workflow:
#
#   Seurat atlas(es)
#        |
#        | optional metadata filtering
#        v
#   sample cells with replacement
#        |
#        | raw counts
#        v
#   synthetic_population
#        |
#        v
#   synthetic_population_set
#        |
#        v
#   combined Seurat object
#
# Reconstruction configuration and annotation configuration
# are intentionally kept in separate YAML files.
# ============================================================


# ============================================================
# Utility: read YAML configuration
# ============================================================

read_reconstruction_yaml <- function(
    path
) {
  
  yaml::read_yaml(path)
}


# ============================================================
# Utility: read annotation YAML
# ============================================================

read_annotation_yaml <- function(
    path
) {
  
  yaml::read_yaml(path)
}


# ============================================================
# Add annotations
#
# `annotations` is expected to be a named list where each
# element has:
#
#   source = metadata column to annotate
#   mapping = named mapping from source values to annotation
#
# Example:
#
# annotations:
#   lineage:
#     source: cell_type
#     mapping:
#       CD4_T: T_cell
#       CD8_T: T_cell
#
#   compartment:
#     source: lineage
#     mapping:
#       T_cell: immune
#       fibroblast: stromal
# ============================================================

add_annotations <- function(
    metadata,
    annotations
) {
  
  if (is.null(annotations)) {
    return(metadata)
  }
  
  for (annotation_name in names(annotations)) {
    
    annotation <- annotations[[annotation_name]]
    
    if (is.null(annotation$source)) {
      stop(
        "Annotation '",
        annotation_name,
        "' does not specify a source column."
      )
    }
    
    if (is.null(annotation$mapping)) {
      stop(
        "Annotation '",
        annotation_name,
        "' does not specify a mapping."
      )
    }
    
    source_column <- annotation$source
    
    if (!source_column %in% colnames(metadata)) {
      stop(
        "Source column '",
        source_column,
        "' was not found in metadata."
      )
    }
    
    mapping <- unlist(
      annotation$mapping,
      use.names = TRUE
    )
    
    values <- as.character(
      metadata[[source_column]]
    )
    
    mapped <- unname(
      mapping[values]
    )
    
    # Preserve NA for values without a mapping
    mapped[
      is.na(values)
    ] <- NA_character_
    
    metadata[[annotation_name]] <-
      mapped
  }
  
  metadata
}


# ============================================================
# Filter atlas metadata
#
# `filter` may be a named list:
#
# filter:
#   tissue: skin
#   species: human
#
# Multiple values can be supplied:
#
# filter:
#   tissue:
#     - skin
#     - tumor
#
# All supplied conditions are ANDed together.
# ============================================================

filter_atlas_metadata <- function(
    metadata,
    filters = NULL
) {
  
  if (is.null(filters)) {
    return(metadata)
  }
  
  keep <- rep(
    TRUE,
    nrow(metadata)
  )
  
  for (column in names(filters)) {
    
    if (!column %in% colnames(metadata)) {
      stop(
        "Filter column '",
        column,
        "' was not found in atlas metadata."
      )
    }
    
    allowed <- filters[[column]]
    
    if (is.null(allowed)) {
      next
    }
    
    allowed <- as.character(
      unlist(allowed)
    )
    
    keep <- keep &
      as.character(metadata[[column]]) %in% allowed
  }
  
  metadata[
    keep,
    ,
    drop = FALSE
  ]
}


# ============================================================
# Extract sampled expression
#
# IMPORTANT:
# The default layer is now `counts`.
#
# Sampling with replacement is preserved because the same
# original cell can occur multiple times in `sampled`.
# ============================================================

extract_sampled_expression <- function(
    seurat,
    sampled,
    assay = NULL,
    layer = "counts"
) {
  
  if (is.null(assay)) {
    assay <- Seurat::DefaultAssay(
      seurat
    )
  }
  
  expression <- Seurat::GetAssayData(
    object = seurat,
    assay = assay,
    layer = layer
  )
  
  missing_cells <- setdiff(
    sampled$original_id,
    colnames(expression)
  )
  
  if (length(missing_cells) > 0) {
    
    stop(
      "Some sampled cells were not found in the ",
      layer,
      " layer: ",
      paste(
        unique(missing_cells),
        collapse = ", "
      )
    )
  }
  
  # --------------------------------------------------------
  # Extract in sampled order.
  #
  # Repeated original IDs are intentional.
  # --------------------------------------------------------
  
  sampled_expression <- expression[
    ,
    sampled$original_id,
    drop = FALSE
  ]
  
  colnames(sampled_expression) <- paste0(
    "cell_",
    sampled$synthetic_id
  )
  
  sampled_expression
}


# ============================================================
# S3 constructor: synthetic_population
# ============================================================

new_synthetic_population <- function(
    expression,
    metadata,
    annotations = NULL,
    sample_id = NULL,
    atlas_id = NULL
) {
  
  if (!is.matrix(expression) &&
      !inherits(expression, "Matrix")) {
    
    stop(
      "`expression` must be a matrix or Matrix object."
    )
  }
  
  if (!is.data.frame(metadata)) {
    stop(
      "`metadata` must be a data.frame."
    )
  }
  
  if (
    ncol(expression) !=
    nrow(metadata)
  ) {
    
    stop(
      "Expression contains ",
      ncol(expression),
      " cells but metadata contains ",
      nrow(metadata),
      " rows."
    )
  }
  
  # --------------------------------------------------------
  # Generate synthetic IDs if absent
  # --------------------------------------------------------
  
  if (!"synthetic_id" %in% colnames(metadata)) {
    
    metadata$synthetic_id <-
      seq_len(nrow(metadata))
  }
  
  # --------------------------------------------------------
  # Make sure expression and metadata agree
  # --------------------------------------------------------
  
  if (
    is.null(colnames(expression))
  ) {
    
    colnames(expression) <- paste0(
      "cell_",
      metadata$synthetic_id
    )
  }
  
  rownames(metadata) <-
    colnames(expression)
  
  # --------------------------------------------------------
  # Add optional sample/atlas identifiers
  # --------------------------------------------------------
  
  if (!is.null(sample_id)) {
    metadata$sample_id <-
      sample_id
  }
  
  if (!is.null(atlas_id)) {
    metadata$atlas_id <-
      atlas_id
  }
  
  # --------------------------------------------------------
  # Apply annotations
  # --------------------------------------------------------
  
  if (!is.null(annotations)) {
    
    metadata <- add_annotations(
      metadata,
      annotations
    )
  }
  
  structure(
    list(
      expression = expression,
      metadata = metadata
    ),
    class = "synthetic_population"
  )
}


# ============================================================
# S3 constructor overload:
# construct directly from a Seurat object
# ============================================================

new_synthetic_population_from_seurat <- function(
    seurat,
    sampled,
    annotations = NULL,
    assay = NULL,
    layer = "counts",
    sample_id = NULL,
    atlas_id = NULL
) {
  
  expression <- extract_sampled_expression(
    seurat = seurat,
    sampled = sampled,
    assay = assay,
    layer = layer
  )
  
  metadata <- seurat@meta.data[
    sampled$original_id,
    ,
    drop = FALSE
  ]
  
  rownames(metadata) <-
    colnames(expression)
  
  metadata$original_id <-
    sampled$original_id
  
  metadata$synthetic_id <-
    sampled$synthetic_id
  
  if ("cell_type" %in% colnames(sampled)) {
    
    metadata$cell_type <-
      sampled$cell_type
  }
  
  new_synthetic_population(
    expression = expression,
    metadata = metadata,
    annotations = annotations,
    sample_id = sample_id,
    atlas_id = atlas_id
  )
}


# ============================================================
# Sample one synthetic population
#
# `cell_counts` is a named integer vector:
#
# c(
#   CD4_T = 100,
#   CD8_T = 200,
#   fibroblast = 50
# )
#
# Sampling is WITH replacement.
# ============================================================

sample_synthetic_population <- function(
    seurat,
    cell_counts,
    cell_type_column = "cell_type",
    assay = NULL,
    layer = "counts",
    seed = NULL,
    annotations = NULL,
    sample_id = NULL,
    atlas_id = NULL,
    metadata_filter = NULL
) {
  
  if (!is.null(seed)) {
    set.seed(seed)
  }
  
  if (is.null(assay)) {
    assay <- Seurat::DefaultAssay(seurat)
  }
  
  metadata <- seurat@meta.data
  
  # --------------------------------------------------------
  # Validate cell-type column
  # --------------------------------------------------------
  
  if (!cell_type_column %in% colnames(metadata)) {
    stop(
      "Cell type column '",
      cell_type_column,
      "' was not found in Seurat metadata."
    )
  }
  
  # --------------------------------------------------------
  # Filter atlas before sampling
  # --------------------------------------------------------
  
  filtered_metadata <- filter_atlas_metadata(
    metadata,
    metadata_filter
  )
  
  available_ids <- rownames(
    filtered_metadata
  )
  
  # --------------------------------------------------------
  # Storage
  # --------------------------------------------------------
  
  sampled_list <- list()
  sampling_report <- list()
  
  # --------------------------------------------------------
  # Sample each requested cell type
  # --------------------------------------------------------
  
  for (cell_type in names(cell_counts)) {
    
    requested <- as.integer(
      cell_counts[[cell_type]]
    )
    
    if (
      is.na(requested) ||
      requested <= 0
    ) {
      next
    }
    
    available <- available_ids[
      filtered_metadata[
        available_ids,
        cell_type_column
      ] == cell_type
    ]
    
    n_available <- length(
      available
    )
    
    # ----------------------------------------------------
    # Cell type absent from this atlas
    # ----------------------------------------------------
    
    if (n_available == 0) {
      
      sampling_report[[cell_type]] <- data.frame(
        sample_id = sample_id,
        cell_type = cell_type,
        n_available = 0L,
        n_sampled = 0L,
        with_replacement = NA,
        stringsAsFactors = FALSE
      )
      
      next
    }
    
    # ----------------------------------------------------
    # requested <= available:
    # sample without replacement
    # ----------------------------------------------------
    
    if (requested <= n_available) {
      
      sampled_ids <- sample(
        available,
        size = requested,
        replace = FALSE
      )
      
      with_replacement <- FALSE
      
      # ----------------------------------------------------
      # requested > available:
      # include every cell once, then sample additional
      # cells with replacement
      # ----------------------------------------------------
      
    } else {
      
      mandatory <- sample(
        available,
        size = n_available,
        replace = FALSE
      )
      
      n_additional <-
        requested - n_available
      
      additional <- sample(
        available,
        size = n_additional,
        replace = TRUE
      )
      
      sampled_ids <- c(
        mandatory,
        additional
      )
      
      # Randomize final ordering
      sampled_ids <- sample(
        sampled_ids,
        size = length(sampled_ids),
        replace = FALSE
      )
      
      with_replacement <- TRUE
    }
    
    # ----------------------------------------------------
    # Store sampled cells
    # ----------------------------------------------------
    
    sampled_list[[cell_type]] <- data.frame(
      original_id = sampled_ids,
      cell_type = cell_type,
      stringsAsFactors = FALSE
    )
    
    # ----------------------------------------------------
    # Store sampling report
    # ----------------------------------------------------
    
    sampling_report[[cell_type]] <- data.frame(
      sample_id = sample_id,
      cell_type = cell_type,
      n_available = n_available,
      n_sampled = length(sampled_ids),
      with_replacement = with_replacement,
      stringsAsFactors = FALSE
    )
  }
  
  # --------------------------------------------------------
  # Combine sampled cells
  # --------------------------------------------------------
  
  if (length(sampled_list) == 0) {
    
    sampled <- data.frame(
      original_id = character(),
      cell_type = character(),
      stringsAsFactors = FALSE
    )
    
  } else {
    
    sampled <- do.call(
      rbind,
      sampled_list
    )
    
    rownames(sampled) <- NULL
  }
  
  # --------------------------------------------------------
  # Combine sampling report
  # --------------------------------------------------------
  
  if (length(sampling_report) == 0) {
    
    sampling_report_df <- data.frame(
      sample_id = character(),
      cell_type = character(),
      n_available = integer(),
      n_sampled = integer(),
      with_replacement = logical(),
      stringsAsFactors = FALSE
    )
    
  } else {
    
    sampling_report_df <- do.call(
      rbind,
      sampling_report
    )
    
    rownames(sampling_report_df) <- NULL
  }
  
  # --------------------------------------------------------
  # Generate synthetic IDs
  # --------------------------------------------------------
  
  sampled$synthetic_id <- seq_len(
    nrow(sampled)
  )
  
  # --------------------------------------------------------
  # Construct synthetic population
  # --------------------------------------------------------
  
  population <-
    new_synthetic_population_from_seurat(
      seurat = seurat,
      sampled = sampled,
      annotations = annotations,
      assay = assay,
      layer = layer,
      sample_id = sample_id,
      atlas_id = atlas_id
    )
  
  # --------------------------------------------------------
  # Reconstruction statistics
  # --------------------------------------------------------
  
  requested_counts <- cell_counts
  
  sampled_counts <- table(
    sampled$cell_type
  )
  
  sampled_counts <- as.integer(
    sampled_counts
  )
  
  names(sampled_counts) <-
    names(table(sampled$cell_type))
  
  missing_types <- setdiff(
    names(requested_counts),
    names(sampled_counts)
  )
  
  population$statistics <- list(
    requested = requested_counts,
    sampled = sampled_counts,
    missing_from_atlas = missing_types,
    n_requested = sum(
      requested_counts
    ),
    n_sampled = nrow(sampled)
  )
  
  # --------------------------------------------------------
  # Sampling report
  # --------------------------------------------------------
  
  population$sampling_report <-
    sampling_report_df
  
  population
}

# ============================================================
# S3 annotation method
# ============================================================

annotate.synthetic_population <- function(
    x,
    annotations
) {
  
  x$metadata <- add_annotations(
    x$metadata,
    annotations
  )
  
  x
}


# ============================================================
# S3 print method
# ============================================================

print.synthetic_population <- function(
    x,
    ...
) {
  
  cat(
    "Synthetic population\n"
  )
  
  cat(
    "Cells:",
    ncol(x$expression),
    "\n"
  )
  
  cat(
    "Genes:",
    nrow(x$expression),
    "\n"
  )
  
  if (!is.null(x$statistics)) {
    
    cat(
      "Requested:",
      x$statistics$n_requested,
      "\n"
    )
    
    cat(
      "Sampled:",
      x$statistics$n_sampled,
      "\n"
    )
  }
  
  invisible(x)
}


# ============================================================
# S3 constructor: synthetic_population_set
# ============================================================

new_synthetic_population_set <- function(
    populations,
    reconstruction = NULL,
    summary = NULL,
    sample_metadata = NULL
) {
  
  if (!is.list(populations)) {
    stop(
      "`populations` must be a list."
    )
  }
  
  if (is.null(names(populations))) {
    
    names(populations) <- paste0(
      "sample_",
      seq_along(populations)
    )
  }
  
  valid <- vapply(
    populations,
    inherits,
    logical(1),
    what = "synthetic_population"
  )
  
  if (any(!valid)) {
    
    stop(
      "All elements of `populations` must be ",
      "synthetic_population objects."
    )
  }
  
  structure(
    list(
      populations = populations,
      reconstruction = reconstruction,
      summary = summary,
      sample_metadata = sample_metadata
    ),
    class = "synthetic_population_set"
  )
}


# ============================================================
# S3 annotation method for population set
# ============================================================

annotate.synthetic_population_set <- function(
    x,
    annotations
) {
  
  x$populations <- lapply(
    x$populations,
    function(population) {
      
      annotate(
        population,
        annotations
      )
    }
  )
  
  x
}


# ============================================================
# S3 conversion: one population -> Seurat
# ============================================================

as.Seurat.synthetic_population <- function(
    x,
    assay_name = "RNA"
) {
  
  expression <- x$expression
  
  metadata <- x$metadata
  
  if (
    ncol(expression) !=
    nrow(metadata)
  ) {
    
    stop(
      "Expression and metadata dimensions do not match."
    )
  }
  
  # --------------------------------------------------------
  # Ensure unique IDs within population
  # --------------------------------------------------------
  
  cell_ids <- paste0(
    "cell_",
    metadata$synthetic_id
  )
  
  colnames(expression) <-
    cell_ids
  
  rownames(metadata) <-
    cell_ids
  
  # --------------------------------------------------------
  # Create Seurat object
  #
  # expression contains RAW COUNTS.
  # --------------------------------------------------------
  
  result <- Seurat::CreateSeuratObject(
    counts = expression,
    assay = assay_name,
    meta.data = metadata
  )
  
  if (!is.null(x$statistics)) {
    
    result@misc$synthetic_reconstruction <-
      list(
        statistics = x$statistics
      )
  }
  
  result
}


# ============================================================
# S3 conversion:
# population set -> ONE Seurat object
#
# IMPORTANT:
# We combine expression matrices FIRST and only then create
# the Seurat object.
#
# This avoids Seurat merge problems and guarantees that the
# sampled expression is retained.
# ============================================================

as.Seurat.synthetic_population_set <- function(
    x,
    assay_name = "RNA"
) {
  
  if (
    length(x$populations) == 0
  ) {
    
    stop(
      "The synthetic population set contains no populations."
    )
  }
  
  expressions <- vector(
    "list",
    length(x$populations)
  )
  
  metadata <- vector(
    "list",
    length(x$populations)
  )
  
  sample_ids <- names(
    x$populations
  )
  
  # --------------------------------------------------------
  # Process populations
  # --------------------------------------------------------
  
  for (i in seq_along(x$populations)) {
    
    sample_id <- sample_ids[i]
    
    population <- x$populations[[i]]
    
    expression <- population$expression
    
    population_metadata <-
      population$metadata
    
    # ----------------------------------------------------
    # Generate globally unique synthetic cell names
    # ----------------------------------------------------
    
    cell_ids <- paste0(
      sample_id,
      "_cell_",
      population_metadata$synthetic_id
    )
    
    colnames(expression) <-
      cell_ids
    
    rownames(population_metadata) <-
      cell_ids
    
    # ----------------------------------------------------
    # Validate
    # ----------------------------------------------------
    
    if (
      ncol(expression) !=
      nrow(population_metadata)
    ) {
      
      stop(
        "Population '",
        sample_id,
        "' contains ",
        ncol(expression),
        " expression cells but ",
        nrow(population_metadata),
        " metadata rows."
      )
    }
    
    if (!identical(
      colnames(expression),
      rownames(population_metadata)
    )) {
      
      stop(
        "Expression and metadata cell IDs do not ",
        "match for population '",
        sample_id,
        "'."
      )
    }
    
    population_metadata$sample_id <-
      sample_id
    
    expressions[[i]] <-
      expression
    
    metadata[[i]] <-
      population_metadata
  }
  
  # --------------------------------------------------------
  # Combine raw counts
  # --------------------------------------------------------
  
  combined_expression <- do.call(
    cbind,
    expressions
  )
  
  # --------------------------------------------------------
  # Combine metadata
  # --------------------------------------------------------
  
  combined_metadata <- do.call(
    rbind,
    metadata
  )
  
  # --------------------------------------------------------
  # Final validation
  # --------------------------------------------------------
  
  if (
    ncol(combined_expression) !=
    nrow(combined_metadata)
  ) {
    
    stop(
      "Combined expression and metadata dimensions ",
      "do not match."
    )
  }
  
  if (!identical(
    colnames(combined_expression),
    rownames(combined_metadata)
  )) {
    
    stop(
      "Combined expression column names and metadata ",
      "rownames do not match."
    )
  }
  
  # --------------------------------------------------------
  # Create final Seurat object
  # --------------------------------------------------------
  
  result <- Seurat::CreateSeuratObject(
    counts = combined_expression,
    assay = assay_name,
    meta.data = combined_metadata
  )
  
  # --------------------------------------------------------
  # Attach reconstruction information
  # --------------------------------------------------------
  
  result@misc$synthetic_reconstruction <- list(
    
    summary =
      x$summary,
    
    reconstruction =
      x$reconstruction,
    
    sample_metadata =
      x$sample_metadata,
    
    population_statistics =
      lapply(
        x$populations,
        function(population) {
          population$statistics
        }
      )
  )
  
  result
}


# ============================================================
# S3 print method for population set
# ============================================================

print.synthetic_population_set <- function(
    x,
    ...
) {
  
  cat(
    "Synthetic population set\n"
  )
  
  cat(
    "Populations:",
    length(x$populations),
    "\n"
  )
  
  cat(
    "Samples:",
    paste(
      names(x$populations),
      collapse = ", "
    ),
    "\n"
  )
  
  invisible(x)
}


# ============================================================
# Read annotation configuration
# ============================================================

load_annotations <- function(
    annotation_yaml
) {
  
  config <- read_annotation_yaml(
    annotation_yaml
  )
  
  if (
    is.null(config$annotations)
  ) {
    
    stop(
      "Annotation YAML does not contain ",
      "`annotations`."
    )
  }
  
  config$annotations
}


# ============================================================
# Sample an entire deconvolution result
#
# deconvolution:
#
#             CD4_T  CD8_T  fibroblast
# sample_1      100    200          50
# sample_2       80    150          70
#
# Each row becomes a synthetic population.
# ============================================================

sample_synthetic_population_set <- function(
    seurat = NULL,
    counts = NULL,
    cell_type_column = "cell_type",
    atlases = NULL,
    deconvolution = NULL,
    assay = NULL,
    layer = "counts",
    annotations = NULL,
    atlas_filters = NULL,
    seed = NULL
) {
  
  if (is.null(atlases)) {
    
    if (is.null(seurat)) {
      stop(
        "Either `seurat` or `atlases` must be supplied."
      )
    }
    
    atlases <- list(
      atlas = seurat
    )
  }
  
  if (is.null(deconvolution)) {
    
    if (is.null(counts)) {
      stop(
        "Either `counts` or `deconvolution` must be supplied."
      )
    }
    
    deconvolution <- counts
  }
  
  if (inherits(atlases, "Seurat")) {
    atlases <- list(
      atlas = atlases
    )
  }
  
  if (!is.list(atlases)) {
    stop(
      "`atlases` must be a Seurat object or a list of ",
      "Seurat objects."
    )
  }
  
  if (is.null(names(atlases))) {
    names(atlases) <- paste0(
      "atlas_",
      seq_along(atlases)
    )
  }
  
  if (!is.data.frame(deconvolution)) {
    deconvolution <- as.data.frame(
      deconvolution,
      check.names = FALSE
    )
  }
  
  if (is.null(rownames(deconvolution))) {
    rownames(deconvolution) <- paste0(
      "sample_",
      seq_len(nrow(deconvolution))
    )
  }
  
  if (!is.null(seed)) {
    set.seed(seed)
  }
  
  populations <- list()
  reconstruction_statistics <- list()
  
  # Collect sampling reports from all samples/atlases
  sampling_reports <- list()
  
  # ========================================================
  # Process each deconvolution sample
  # ========================================================
  
  for (
    sample_index in seq_len(
      nrow(deconvolution)
    )
  ) {
    
    sample_id <- rownames(
      deconvolution
    )[sample_index]
    
    requested <- as.integer(
      round(
        as.numeric(
          deconvolution[
            sample_index,
            ,
            drop = TRUE
          ]
        )
      )
    )
    
    names(requested) <-
      colnames(deconvolution)
    
    requested <- requested[
      !is.na(requested) &
        requested > 0
    ]
    
    remaining <- requested
    
    sample_populations <- list()
    atlas_statistics <- list()
    
    # ====================================================
    # Process atlases
    # ====================================================
    
    for (atlas_id in names(atlases)) {
      
      if (length(remaining) == 0) {
        break
      }
      
      atlas <- atlases[[atlas_id]]
      
      if (!inherits(atlas, "Seurat")) {
        stop(
          "Atlas '",
          atlas_id,
          "' is not a Seurat object."
        )
      }
      
      filters <- NULL
      
      if (!is.null(atlas_filters)) {
        
        if (
          atlas_id %in%
          names(atlas_filters)
        ) {
          filters <-
            atlas_filters[[atlas_id]]
        }
      }
      
      atlas_metadata <- atlas@meta.data
      
      filtered_metadata <- filter_atlas_metadata(
        atlas_metadata,
        filters
      )
      
      if (
        !cell_type_column %in%
        colnames(filtered_metadata)
      ) {
        stop(
          "Cell type column '",
          cell_type_column,
          "' was not found in atlas '",
          atlas_id,
          "'."
        )
      }
      
      available_types <- unique(
        as.character(
          filtered_metadata[
            ,
            cell_type_column
          ]
        )
      )
      
      atlas_requested <- remaining[
        names(remaining) %in%
          available_types
      ]
      
      if (length(atlas_requested) == 0) {
        
        # Report requested types that aren't available
        # in this atlas.
        
        unavailable_report <- data.frame(
          sample_id = sample_id,
          cell_type = names(remaining),
          n_available = 0L,
          n_sampled = 0L,
          with_replacement = NA,
          stringsAsFactors = FALSE
        )
        
        sampling_reports[[length(sampling_reports) + 1]] <- unavailable_report
        
        atlas_statistics[[atlas_id]] <- list(
          requested = integer(),
          sampled = integer(),
          unavailable =
            names(remaining)
        )
        
        next
      }
      
      # ------------------------------------------------
      # Sample atlas
      # ------------------------------------------------
      
      population <- sample_synthetic_population(
        seurat = atlas,
        cell_counts = atlas_requested,
        cell_type_column = cell_type_column,
        assay = assay,
        layer = layer,
        seed = NULL,
        annotations = annotations,
        sample_id = sample_id,
        atlas_id = atlas_id,
        metadata_filter = filters
      )
      
      sample_populations[[atlas_id]] <-
        population
      
      # ------------------------------------------------
      # Collect sampling report
      # ------------------------------------------------
      
      if (
        !is.null(
          population$sampling_report
        )
      ) {
        
        report <-
          population$sampling_report
        
        report$atlas_id <-
          atlas_id
        
        sampling_reports[[length(sampling_reports) + 1]] <- report
      }
      
      # ------------------------------------------------
      # Remove satisfied cell types
      # ------------------------------------------------
      
      sampled_types <- names(
        atlas_requested
      )
      
      remaining <- remaining[
        !names(remaining) %in%
          sampled_types
      ]
      
      atlas_statistics[[atlas_id]] <- list(
        requested = atlas_requested,
        sampled = atlas_requested,
        unavailable = setdiff(
          names(atlas_requested),
          available_types
        )
      )
    }
    
    # ====================================================
    # Combine atlas populations
    # ====================================================
    
    if (length(sample_populations) == 1) {
      
      population <-
        sample_populations[[1]]
      
    } else if (
      length(sample_populations) > 1
    ) {
      
      expressions <- lapply(
        sample_populations,
        function(p) {
          p$expression
        }
      )
      
      metadata <- lapply(
        sample_populations,
        function(p) {
          p$metadata
        }
      )
      
      combined_expression <- do.call(
        cbind,
        expressions
      )
      
      combined_metadata <- do.call(
        rbind,
        metadata
      )
      
      combined_metadata$synthetic_id <-
        seq_len(
          nrow(combined_metadata)
        )
      
      colnames(combined_expression) <-
        paste0(
          "cell_",
          combined_metadata$synthetic_id
        )
      
      rownames(combined_metadata) <-
        colnames(combined_expression)
      
      population <- new_synthetic_population(
        expression =
          combined_expression,
        metadata =
          combined_metadata
      )
      
    } else {
      
      population <- new_synthetic_population(
        expression =
          matrix(
            nrow = 0,
            ncol = 0
          ),
        metadata =
          data.frame()
      )
    }
    
    # ====================================================
    # Reconstruction statistics
    # ====================================================
    
    sampled_total <- sum(
      vapply(
        sample_populations,
        function(p) {
          ncol(p$expression)
        },
        numeric(1)
      )
    )
    
    population$statistics <- list(
      sample_id = sample_id,
      requested = requested,
      sampled = sampled_total,
      unavailable_cell_types =
        names(remaining),
      atlases = atlas_statistics
    )
    
    populations[[sample_id]] <-
      population
    
    reconstruction_statistics[[sample_id]] <-
      population$statistics
  }
  
  # ========================================================
  # Combine sampling reports
  # ========================================================
  
  if (length(sampling_reports) > 0) {
    
    sampling_report <- do.call(
      rbind,
      sampling_reports
    )
    
    rownames(sampling_report) <- NULL
    
    # Put the main requested columns first.
    sampling_report <- sampling_report[
      ,
      c(
        "sample_id",
        "cell_type",
        "n_available",
        "n_sampled",
        "with_replacement",
        "atlas_id"
      ),
      drop = FALSE
    ]
    
  } else {
    
    sampling_report <- data.frame(
      sample_id = character(),
      cell_type = character(),
      n_available = integer(),
      n_sampled = integer(),
      with_replacement = logical(),
      atlas_id = character(),
      stringsAsFactors = FALSE
    )
  }
  
  # ========================================================
  # Construct population set
  # ========================================================
  
  result <- new_synthetic_population_set(
    populations =
      populations,
    
    reconstruction =
      reconstruction_statistics,
    
    summary = list(
      n_samples =
        length(populations),
      
      n_atlases =
        length(atlases),
      
      layer =
        layer,
      
      cell_type_column =
        cell_type_column
    ),
    
    sample_metadata =
      data.frame(
        sample_id =
          names(populations),
        stringsAsFactors =
          FALSE
      )
  )
  
  # --------------------------------------------------------
  # Add sampling report to population set
  # --------------------------------------------------------
  
  result$sampling_report <-
    sampling_report
  
  result
}

# ============================================================
# Filesystem-level reconstruction
#
# Reconstruction YAML contains:
#
# deconvolution_csv: ...
# atlas_rds:
#   atlas_1: ...
#   atlas_2: ...
# output_rds: ...
#
# Optional:
#
# cell_type_column: cell_type
#
# atlas_filters:
#   atlas_1:
#     tissue: skin
#
#   atlas_2:
#     tissue: tumor
#
# annotation_yaml is intentionally separate.
# ============================================================

reconstruct_from_yaml <- function(
    reconstruction_yaml,
    annotation_yaml = NULL,
    seed = NULL
) {
  
  # ========================================================
  # Read configuration
  # ========================================================
  
  config <- yaml::read_yaml(
    reconstruction_yaml
  )
  
  # --------------------------------------------------------
  # Validate configuration structure
  # --------------------------------------------------------
  
  if (is.null(config$paths)) {
    stop(
      "Reconstruction YAML must contain a `paths` section."
    )
  }
  
  if (is.null(config$sampling)) {
    stop(
      "Reconstruction YAML must contain a `sampling` section."
    )
  }
  
  required_paths <- c(
    "atlas_rds",
    "deconvolution_csv",
    "output_rds"
  )
  
  missing_paths <- required_paths[
    !required_paths %in% names(config$paths)
  ]
  
  if (length(missing_paths) > 0) {
    stop(
      "The `paths` section is missing: ",
      paste(
        missing_paths,
        collapse = ", "
      )
    )
  }
  
  # ========================================================
  # Read deconvolution results
  # ========================================================
  
  deconvolution <- utils::read.csv(
    config$paths$deconvolution_csv,
    row.names = 1,
    check.names = FALSE
  )
  
  # ========================================================
  # Read atlases
  #
  # Expected YAML:
  #
  # atlas_rds:
  #   CD4:
  #     rds: "..."
  #     filters:
  #       TissueType: "..."
  #       CancerType: "..."
  # ========================================================
  
  atlas_config <- config$paths$atlas_rds
  
  if (!is.list(atlas_config)) {
    stop(
      "`paths$atlas_rds` must contain a named list of ",
      "atlases."
    )
  }
  
  atlas_paths <- lapply(
    atlas_config,
    function(x) {
      
      if (is.null(x$rds)) {
        stop(
          "Each atlas under `paths$atlas_rds` must ",
          "contain an `rds` entry."
        )
      }
      
      x$rds
    }
  )
  
  atlases <- lapply(
    atlas_paths,
    readRDS
  )
  
  names(atlases) <- names(
    atlas_config
  )
  
  # ========================================================
  # Extract atlas-specific metadata filters
  # ========================================================
  
  atlas_filters <- lapply(
    atlas_config,
    function(x) {
      
      if (is.null(x$filters)) {
        return(NULL)
      }
      
      x$filters
    }
  )
  
  # ========================================================
  # Read annotations
  #
  # By default, use the path in:
  #
  # paths:
  #   annotations_yaml: "..."
  #
  # An explicitly supplied annotation_yaml argument takes
  # precedence.
  # ========================================================
  
  if (is.null(annotation_yaml)) {
    
    annotation_yaml <-
      config$paths$annotations_yaml
  }
  
  annotations <- NULL
  
  if (!is.null(annotation_yaml)) {
    
    if (!file.exists(annotation_yaml)) {
      stop(
        "Annotation YAML was not found: ",
        annotation_yaml
      )
    }
    
    annotation_config <- yaml::read_yaml(
      annotation_yaml
    )
    
    annotations <-
      annotation_config$annotations
  }
  
  # ========================================================
  # Sampling configuration
  # ========================================================
  
  sampling <- config$sampling
  
  # --------------------------------------------------------
  # Cell type column
  # --------------------------------------------------------
  
  cell_type_column <-
    if (
      is.null(
        sampling$cell_type_column
      )
    ) {
      "cell_type"
    } else {
      sampling$cell_type_column
    }
  
  # --------------------------------------------------------
  # Assay
  # --------------------------------------------------------
  
  assay <-
    if (
      is.null(
        sampling$assay
      )
    ) {
      NULL
    } else {
      sampling$assay
    }
  
  # --------------------------------------------------------
  # Layer
  # --------------------------------------------------------
  
  layer <-
    if (
      is.null(
        sampling$layer
      )
    ) {
      "counts"
    } else {
      sampling$layer
    }
  
  # --------------------------------------------------------
  # Seed
  #
  # Explicit function argument takes precedence over YAML.
  # --------------------------------------------------------
  
  if (is.null(seed)) {
    
    seed <- sampling$seed
  }
  
  # ========================================================
  # Reconstruct synthetic populations
  # ========================================================
  
  population_set <-
    sample_synthetic_population_set(
      deconvolution =
        deconvolution,
      
      atlases =
        atlases,
      
      cell_type_column =
        cell_type_column,
      
      assay =
        assay,
      
      layer =
        layer,
      
      annotations =
        annotations,
      
      atlas_filters =
        atlas_filters,
      
      seed =
        seed
    )
  
  # ========================================================
  # Convert to Seurat
  # ========================================================
  
  result <- as.Seurat(
    population_set
  )
  
  # ========================================================
  # Store reconstruction metadata
  # ========================================================
  
  result@misc$synthetic_reconstruction <- list(
    
    config =
      config,
    
    annotation_yaml =
      annotation_yaml,
    
    seed =
      seed,
    
    statistics =
      population_set$reconstruction,
    
    sampling_report =
      population_set$sampling_report,
    
    summary =
      population_set$summary
  )
  
  # ========================================================
  # Save final object
  # ========================================================
  
  saveRDS(
    result,
    config$paths$output_seurat
  )
  
  saveRDS(
    population_set,
    config$paths$output_rds
  )
  
  # ========================================================
  # Return reconstructed Seurat object
  # ========================================================
  
  population_set
}

# ============================================================
# Extract annotation YAML from one or multiple Seurat atlases
#
# Example:
#
# extract_annotation_yaml(
#     seurat = list(
#         atlas_1 = atlas_1,
#         atlas_2 = atlas_2
#     ),
#     columns = c(
#         "cell_type",
#         "lineage",
#         "compartment"
#     ),
#     output_yaml = "annotations.yaml"
# )
#
# Produces:
#
# annotations:
#   lineage:
#     source: cell_type
#     mapping:
#       ...
#
#   compartment:
#     source: lineage
#     mapping:
#       ...
# ============================================================

extract_annotation_yaml <- function(
    seurat,
    columns,
    output_yaml
) {
  
  # --------------------------------------------------------
  # Normalize to list
  # --------------------------------------------------------
  
  if (inherits(
    seurat,
    "Seurat"
  )) {
    
    seurat_objects <- list(
      atlas = seurat
    )
    
  } else if (
    is.list(seurat)
  ) {
    
    seurat_objects <- seurat
    
    if (
      is.null(
        names(seurat_objects)
      )
    ) {
      
      names(seurat_objects) <-
        paste0(
          "atlas_",
          seq_along(
            seurat_objects
          )
        )
    }
    
  } else {
    
    stop(
      "`seurat` must be either a Seurat object ",
      "or a list of Seurat objects."
    )
  }
  
  # --------------------------------------------------------
  # Validate objects
  # --------------------------------------------------------
  
  is_seurat <- vapply(
    seurat_objects,
    function(x) {
      inherits(
        x,
        "Seurat"
      )
    },
    logical(1)
  )
  
  if (any(!is_seurat)) {
    
    bad <- names(
      seurat_objects
    )[!is_seurat]
    
    stop(
      "The following objects are not Seurat objects: ",
      paste(
        bad,
        collapse = ", "
      )
    )
  }
  
  # --------------------------------------------------------
  # Validate hierarchy
  # --------------------------------------------------------
  
  if (
    length(columns) < 2
  ) {
    
    stop(
      "`columns` must contain at least two metadata ",
      "columns."
    )
  }
  
  annotations <- list()
  
  # --------------------------------------------------------
  # Build each annotation relationship
  # --------------------------------------------------------
  
  for (
    i in seq_len(
      length(columns) - 1
    )
  ) {
    
    source_col <- columns[i]
    
    annotation_col <-
      columns[i + 1]
    
    mappings <- list()
    
    # ----------------------------------------------------
    # Extract mapping from each atlas
    # ----------------------------------------------------
    
    for (
      atlas_id in
      names(seurat_objects)
    ) {
      
      atlas <-
        seurat_objects[[atlas_id]]
      
      metadata <-
        atlas@meta.data
      
      missing_columns <- setdiff(
        c(
          source_col,
          annotation_col
        ),
        colnames(metadata)
      )
      
      if (
        length(missing_columns) > 0
      ) {
        
        stop(
          "Atlas '",
          atlas_id,
          "' is missing metadata column(s): ",
          paste(
            missing_columns,
            collapse = ", "
          )
        )
      }
      
      mapping_data <- unique(
        metadata[
          ,
          c(
            source_col,
            annotation_col
          ),
          drop = FALSE
        ]
      )
      
      mapping_data <- mapping_data[
        !is.na(mapping_data[[source_col]]) &
          !is.na(mapping_data[[annotation_col]]),
        ,
        drop = FALSE
      ]
      
      # ------------------------------------------------
      # Verify one-to-one mapping within atlas
      # ------------------------------------------------
      
      counts <- table(
        mapping_data[[source_col]]
      )
      
      ambiguous <- names(
        counts[
          counts > 1
        ]
      )
      
      if (
        length(ambiguous) > 0
      ) {
        
        stop(
          "Atlas '",
          atlas_id,
          "' contains ambiguous mappings for ",
          source_col,
          " -> ",
          annotation_col,
          ": ",
          paste(
            ambiguous,
            collapse = ", "
          )
        )
      }
      
      mappings[[atlas_id]] <-
        mapping_data
    }
    
    # ----------------------------------------------------
    # Combine all atlases
    # ----------------------------------------------------
    
    combined <- do.call(
      rbind,
      mappings
    )
    
    combined <- unique(
      combined
    )
    
    # ----------------------------------------------------
    # Check cross-atlas consistency
    # ----------------------------------------------------
    
    counts <- table(
      combined[[source_col]]
    )
    
    ambiguous <- names(
      counts[
        counts > 1
      ]
    )
    
    if (
      length(ambiguous) > 0
    ) {
      
      conflict_text <- vapply(
        ambiguous,
        function(value) {
          
          values <- unique(
            combined[
              combined[[source_col]] == value,
              annotation_col
            ]
          )
          
          paste(
            value,
            "->",
            paste(
              values,
              collapse = " / "
            )
          )
        },
        character(1)
      )
      
      stop(
        "Annotation mapping is inconsistent across ",
        "atlases:\n",
        paste(
          conflict_text,
          collapse = "\n"
        )
      )
    }
    
    mapping <-
      combined[[annotation_col]]
    
    names(mapping) <-
      combined[[source_col]]
    
    annotations[[annotation_col]] <-
      list(
        source =
          source_col,
        mapping =
          as.list(mapping)
      )
  }
  
  # --------------------------------------------------------
  # Write YAML
  # --------------------------------------------------------
  
  config <- list(
    annotations =
      annotations
  )
  
  yaml::write_yaml(
    config,
    output_yaml
  )
  
  invisible(config)
}


# ============================================================
# Convenience aliases
# ============================================================

annotate <- function(
    x,
    annotations
) {
  
  UseMethod(
    "annotate"
  )
}


as.Seurat <- function(
    x,
    ...
) {
  
  UseMethod(
    "as.Seurat"
  )
}


# ============================================================
# Register S3 methods
# ============================================================

# These registrations are useful when the functions are placed
# in a package. They are harmless in a normal sourced script.
# ============================================================

# S3 method dispatch will find:
#
#   annotate.synthetic_population
#   annotate.synthetic_population_set
#
#   as.Seurat.synthetic_population
#   as.Seurat.synthetic_population_set
#
# automatically when these functions are defined in the
# current environment.