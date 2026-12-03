# State-hierarchy node table
#
# Workflow
#   get_resolution_grid()            cluster at several resolutions (state_res.*)
#   compute_tree_edges()             parent -> child flows between resolutions
#   add_resolved_hierarchy_columns() core lineage path per cell
#   default_node_metrics()           standard metric list for an object
#   analyze_state_hierarchy()        run node metrics at every node -> one CSV
#
# analyze_state_hierarchy(object, metrics, output_dir) visits every node
# (one cluster at one resolution) and calls each metric on that node's cells.
#
# A metric is built with node_metric(prepare):
#   prepare(metadata)      runs once; does whole-dataset work, returns...
#   function(cells, node)  runs per node; returns a named list of single values.
#                          cells = row indices into metadata
#                          node  = list(resolution, cluster, node_id,
#                                       column, child_column)
#                          child_column is NULL at the finest resolution.
# Every node must return the same names (use NA where a value doesn't apply).
#
# Built-in metrics
#   metric_phase_summary()   n_phase_scored, cycle_entropy, cycle_dominance, phase_prop_*
#   metric_donors()          n_donors, donor_entropy
#   metric_conditions()      n_conditions
#   metric_summary_stats()   <col>_mean, <col>_median, <col>_sd (or _sum)
#   metric_cycle_counts()    n_<state> ..., n_other
#   metric_value_counts()    <col>_<value> ..., <col>_n_missing
#   metric_split_cycle()     n_children, cycle_association_*
#   metric_module_scores()   ModuleScore_mean_<cell type>, ModuleScore_sum_<cell type>
#
# default_node_metrics(object, ...) returns all of the above, configured for
# the object (optional metrics are skipped when their columns are missing).


# ==============================================================================
# Clustering and hierarchy helpers
# ==============================================================================

# ---- clustering and resolution columns -----------------------------------------

# Function from Vincent modified to check at different resolutions.
# preprocess = TRUE runs variable features, scaling and PCA on the existing
# normalised data layer; normalize = TRUE also re-runs NormalizeData() first.
get_resolution_grid <- function(
    object,
    resolutions = c(0.1, 0.2, 0.4, 0.8, 1.2),
    prefix = "state_res.",
    preprocess = TRUE,
    normalize = FALSE,
    nfeatures = 2000,
    npcs = 30,
    dims = 1:20,
    algorithm = 1,
    seed = 1
) {
  stopifnot(inherits(object, "Seurat"))
  if (any(!is.finite(resolutions)) || any(resolutions <= 0)) {
    stop("resolutions must contain positive finite values.", call. = FALSE)
  }
  
  set.seed(seed)
  if (preprocess) {
    # the data layer is assumed to be normalised already; set normalize = TRUE
    # only for objects that hold raw counts alone
    if (normalize) object <- Seurat::NormalizeData(object, verbose = FALSE)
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

# All values of cell_cycle_state that annotate_cell_cycle_states() can produce
cell_cycle_state_levels <- function() c("G0", "G1", "S", "G2M", "Unknown")


# ---- tree edges and resolved hierarchy -----------------------------------------

# Function from Vincent to compute tree edges
# Function from Vincent to compute tree edges.
# With base_col, the annotation level (e.g. depth1_label) is the root, so the
# first edges run from each annotation to the first clustering resolution.
# Annotation nodes are named "<base_resolution>_<label>", as in node_table.csv.
compute_tree_edges <- function(object, prefix = "state_res.",
                               base_col = NULL, base_resolution = 0) {
  metadata <- object[[]]
  columns <- resolution_columns(object, prefix)
  resolutions <- as.numeric(substring(columns, nchar(prefix) + 1L))
  
  if (!is.null(base_col)) {
    if (!base_col %in% colnames(metadata)) {
      stop("base_col '", base_col, "' was not found in Seurat metadata.", call. = FALSE)
    }
    if (base_resolution >= min(resolutions)) {
      stop("base_resolution must be below the lowest clustering resolution.", call. = FALSE)
    }
    columns <- c(base_col, columns)
    resolutions <- c(base_resolution, resolutions)
  }
  
  if (length(columns) < 2L) stop("At least two resolutions are required.", call. = FALSE)
  rows <- list()
  row_index <- 1L
  
  for (level_index in seq_len(length(columns) - 1L)) {
    parent_column <- columns[level_index]
    child_column <- columns[level_index + 1L]
    parent_resolution <- resolutions[level_index]
    child_resolution <- resolutions[level_index + 1L]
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


# ---- entropy, divergence and permutation helpers -------------------------------

normalized_entropy <- function(x, levels) {
  x <- as.character(x)
  x <- x[!is.na(x) & x %in% levels]
  if (!length(x) || length(levels) < 2L) return(NA_real_)
  probabilities <- as.numeric(table(factor(x, levels = levels))) / length(x)
  probabilities <- probabilities[probabilities > 0]
  -sum(probabilities * log(probabilities)) / log(length(levels))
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


# ==============================================================================
# Node-table pipeline
# ==============================================================================

# ---- framework -----------------------------------------------------------------

node_metric <- function(prepare, requires = character()) {
  stopifnot(is.function(prepare))
  structure(prepare, requires = requires, class = c("node_metric", "function"))
}

# Every node with its member cells and the columns around it.
#
# Levels, coarsest first: an optional annotation level (base_col, e.g. the
# depth1 cell type labels) at base_resolution, then each clustering resolution.
# Each node knows the next level's column (child_column), so metrics such as
# metric_split_cycle() also describe how each annotation splits into the
# first clustering resolution.
node_index <- function(metadata, clustering_columns, prefix,
                       base_col = NULL, base_resolution = 0) {
  levels_spec <- lapply(clustering_columns, function(column) list(
    column     = column,
    resolution = as.numeric(substring(column, nchar(prefix) + 1L)),
    node_type  = "cluster"
  ))
  if (!is.null(base_col)) {
    levels_spec <- c(list(list(column = base_col, resolution = base_resolution,
                               node_type = "annotation")), levels_spec)
  }
  
  nodes <- list()
  for (i in seq_along(levels_spec)) {
    spec <- levels_spec[[i]]
    child_column <- if (i < length(levels_spec)) levels_spec[[i + 1L]]$column else NULL
    raw    <- metadata[[spec$column]]
    labels <- as.character(raw)
    # annotation levels keep factor order; clusters (and character labels) sort
    groups <- if (spec$node_type == "annotation" && is.factor(raw)) {
      intersect(levels(raw), labels)
    } else {
      sort(unique(labels[!is.na(labels)]))
    }
    for (cluster in groups) {
      nodes[[length(nodes) + 1L]] <- list(
        resolution   = spec$resolution,
        cluster      = cluster,
        node_id      = paste0(resolution_label(spec$resolution), "_", cluster),
        node_type    = spec$node_type,
        column       = spec$column,
        child_column = child_column,
        cells        = which(labels == cluster)
      )
    }
  }
  nodes
}

#' Run metrics over every node and (optionally) write one CSV
#'
#' @param object Seurat object with clustering columns <prefix><resolution>.
#' @param metrics Named list of node_metric() objects, run in order.
#' @param output_dir Directory for the CSV; NULL returns the table only.
#' @param file CSV file name.
#' @param prefix Prefix of the clustering columns.
#' @returns Invisibly, data.frame: resolution, cluster, node_id, n_cells, then
#'   each metric's columns. Attribute "file" holds the CSV path if written.
analyze_state_hierarchy <- function(object, metrics, output_dir = NULL,
                                    file = "node_table.csv",
                                    prefix = "state_res.",
                                    base_col = NULL,
                                    base_resolution = 0) {
  metadata <- object[[]]
  clustering_columns <- resolution_columns(object, prefix)
  
  if (!is.null(base_col)) {
    if (!base_col %in% colnames(metadata)) {
      stop("base_col '", base_col, "' was not found in Seurat metadata.", call. = FALSE)
    }
    min_res <- min(as.numeric(substring(clustering_columns, nchar(prefix) + 1L)))
    if (base_resolution >= min_res) {
      stop("base_resolution (", base_resolution, ") must be below the lowest ",
           "clustering resolution (", min_res, ").", call. = FALSE)
    }
  }
  
  needed  <- unique(unlist(lapply(metrics, attr, "requires")))
  missing <- setdiff(needed, colnames(metadata))
  if (length(missing)) {
    stop("Columns not found in Seurat metadata: ",
         paste(missing, collapse = ", "), call. = FALSE)
  }
  
  nodes <- node_index(metadata, clustering_columns, prefix,
                      base_col = base_col, base_resolution = base_resolution)
  
  spine <- data.frame(
    node_type  = vapply(nodes, `[[`, character(1), "node_type"),
    resolution = vapply(nodes, `[[`, numeric(1), "resolution"),
    cluster    = vapply(nodes, `[[`, character(1), "cluster"),
    node_id    = vapply(nodes, `[[`, character(1), "node_id"),
    n_cells    = vapply(nodes, function(n) length(n$cells), integer(1)),
    stringsAsFactors = FALSE
  )
  
  blocks <- lapply(names(metrics), function(name) {
    per_node <- metrics[[name]](metadata)
    rows <- lapply(nodes, function(node) {
      as.data.frame(as.list(per_node(node$cells, node)),
                    check.names = FALSE, stringsAsFactors = FALSE)
    })
    out <- tryCatch(do.call(rbind, rows), error = function(e) {
      stop("Metric '", name, "' returned different columns for different nodes: ",
           conditionMessage(e), call. = FALSE)
    })
    rownames(out) <- NULL
    out
  })
  blocks <- Filter(function(b) NCOL(b) > 0L, blocks)
  
  result <- do.call(cbind, c(list(spine), blocks))
  dup <- unique(names(result)[duplicated(names(result))])
  if (length(dup)) {
    stop("Metrics produced duplicate column names: ",
         paste(dup, collapse = ", "), call. = FALSE)
  }
  rownames(result) <- NULL
  
  if (!is.null(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    path <- file.path(output_dir, file)
    utils::write.csv(result, path, row.names = FALSE)
    attr(result, "file") <- path
  }
  invisible(result)
}


# ---- metrics ----------------------------------------------------------------------

#' Cell-cycle phase summary (from compute_node_properties())
#' Columns: n_phase_scored, cycle_entropy, cycle_dominance, phase_prop_<phase>
metric_phase_summary <- function(cycle_col, phase_levels = NULL) {
  force(cycle_col); force(phase_levels)
  node_metric(function(metadata) {
    x  <- metadata[[cycle_col]]
    lv <- as.character(if (is.null(phase_levels)) sort(unique(x)) else phase_levels)
    prop_names <- paste0("phase_prop_", make.names(lv))
    function(cells, node) {
      phases <- x[cells]
      pc <- as.numeric(table(factor(phases, levels = lv)))
      n  <- sum(pc)
      c(list(n_phase_scored  = as.integer(n),
             cycle_entropy   = normalized_entropy(phases, lv),
             cycle_dominance = if (n) max(pc) / n else NA_real_),
        stats::setNames(as.list(if (n) pc / n else rep(NA_real_, length(lv))),
                        prop_names))
    }
  }, requires = cycle_col)
}

#' Donor diversity (from compute_node_properties()). Columns: n_donors, donor_entropy
metric_donors <- function(donor_col) {
  force(donor_col)
  node_metric(function(metadata) {
    d  <- metadata[[donor_col]]
    lv <- sort(unique(d))
    function(cells, node) {
      v <- d[cells]
      list(n_donors = length(unique(v[!is.na(v)])),
           donor_entropy = normalized_entropy(v, lv))
    }
  }, requires = donor_col)
}

#' Number of conditions (from compute_node_properties()). Column: n_conditions
metric_conditions <- function(condition_col) {
  force(condition_col)
  node_metric(function(metadata) {
    x <- metadata[[condition_col]]
    function(cells, node) {
      v <- x[cells]
      list(n_conditions = length(unique(v[!is.na(v)])))
    }
  }, requires = condition_col)
}

#' Summary stats of numeric columns (signature columns in
#' compute_node_properties()). Columns: <col>_<summary> for each of
#' summaries ("mean", "median", "sd", "sum"); default mean, median, sd.
metric_summary_stats <- function(cols, summaries = c("mean", "median", "sd")) {
  funs <- list(
    mean   = function(v) mean(v, na.rm = TRUE),
    median = function(v) stats::median(v, na.rm = TRUE),
    sd     = function(v) stats::sd(v, na.rm = TRUE),
    sum    = function(v) sum(v, na.rm = TRUE)
  )
  summaries <- match.arg(summaries, names(funs), several.ok = TRUE)
  force(cols)
  node_metric(function(metadata) {
    vals <- lapply(stats::setNames(cols, cols), function(col) metadata[[col]])
    function(cells, node) {
      unlist(lapply(cols, function(col) {
        stats::setNames(lapply(summaries, function(s) funs[[s]](vals[[col]][cells])),
                        paste0(col, "_", summaries))
      }), recursive = FALSE)
    }
  }, requires = cols)
}

#' Counts of every value of a categorical metadata column
#' (from compute_node_metadata_counts())
#'
#' Columns: <prefix><value> for each level and <missing_name> for cells that
#' are NA, empty or outside the levels. If `levels` is NULL they come from the
#' data: factor levels if the column is a factor, otherwise sorted unique
#' values. The default prefix "<count_col>_" keeps several count columns apart
#' in one CSV.
#' @param safe_names Pass level names through make.names() (e.g. "G2/M" -> "G2.M").
metric_value_counts <- function(count_col, levels = NULL,
                                prefix = paste0(count_col, "_"),
                                missing_name = paste0(prefix, "n_missing"),
                                safe_names = FALSE) {
  force(count_col); force(levels); force(prefix); force(missing_name)
  force(safe_names)
  node_metric(function(metadata) {
    raw <- metadata[[count_col]]
    lv <- if (is.null(levels)) {
      if (is.factor(raw)) base::levels(raw) else sort(unique(raw[!is.na(raw)]))
    } else levels
    lv <- as.character(lv)
    lv <- lv[!is.na(lv) & lv != ""]
    if (anyDuplicated(lv)) stop("Duplicate levels for '", count_col, "'.", call. = FALSE)
    x <- as.character(raw)
    count_names <- paste0(prefix, if (safe_names) make.names(lv) else lv)
    function(cells, node) {
      counts <- as.integer(table(factor(x[cells], levels = lv)))
      out <- stats::setNames(as.list(counts), count_names)
      out[[missing_name]] <- length(cells) - sum(counts)
      out
    }
  }, requires = count_col)
}

#' Counts of each cell-cycle state (from compute_node_cycle_counts())
#' Columns: n_<state> ..., n_other
metric_cycle_counts <- function(cycle_col, state_levels = cell_cycle_state_levels()) {
  metric_value_counts(cycle_col, levels = state_levels, prefix = "n_",
                      missing_name = "n_other", safe_names = TRUE)
}

#' How a node's cell-cycle mix splits at the next resolution
#' (from compute_split_cycle_properties()). NA at the finest resolution.
#' Columns: n_children, cycle_association_observed / _null_mean / _null_q95 /
#' _adjusted / _p
metric_split_cycle <- function(cycle_col, phase_levels = NULL,
                               stratify_cols = character(),
                               n_permutations = 200, seed = 1) {
  force(cycle_col); force(phase_levels); force(stratify_cols)
  force(n_permutations); force(seed)
  node_metric(function(metadata) {
    phase_all <- as.character(metadata[[cycle_col]])
    lv <- if (is.null(phase_levels)) sort(unique(metadata[[cycle_col]])) else phase_levels
    # seed once per run; nodes are visited in the same order as the original
    set.seed(seed)
    empty <- list(n_children = NA_integer_,
                  cycle_association_observed  = NA_real_,
                  cycle_association_null_mean = NA_real_,
                  cycle_association_null_q95  = NA_real_,
                  cycle_association_adjusted  = NA_real_,
                  cycle_association_p         = NA_real_)
    function(cells, node) {
      if (is.null(node$child_column)) return(empty)
      child <- as.character(metadata[[node$child_column]][cells])
      phase <- phase_all[cells]
      child_count <- length(unique(child))
      observed <- cycle_split_association(child, phase, lv)
      
      strata <- if (length(stratify_cols)) {
        interaction(metadata[cells, stratify_cols, drop = FALSE], drop = TRUE)
      }
      null <- numeric(n_permutations)
      if (n_permutations > 0L && child_count > 1L) {
        null <- vapply(seq_len(n_permutations), function(i) {
          cycle_split_association(stratified_permutation(child, strata), phase, lv)
        }, numeric(1))
      }
      null_mean <- if (length(null)) mean(null) else 0
      null_q95  <- if (length(null)) as.numeric(stats::quantile(null, 0.95, names = FALSE)) else 0
      denom <- null_q95 - null_mean
      adjusted <- if (child_count < 2L) 0
      else if (denom > .Machine$double.eps) max(0, min(1, (observed - null_mean) / denom))
      else as.numeric(observed > null_mean)
      list(n_children = child_count,
           cycle_association_observed  = observed,
           cycle_association_null_mean = null_mean,
           cycle_association_null_q95  = null_q95,
           cycle_association_adjusted  = adjusted,
           cycle_association_p = if (length(null)) (1 + sum(null >= observed)) / (1 + length(null)) else NA_real_)
    }
  }, requires = c(cycle_col, stratify_cols))
}

#' Module scores per cell type, summarised per node
#'
#' Scores every cell once per run (in the metric's prepare step) with
#' add_marker_module_scores(), then summarises each cell type's score over the
#' node's cells. The object passed to analyze_state_hierarchy() is not changed.
#' Columns: <prefix><summary>_<cell type>, grouped by summary, e.g.
#' ModuleScore_mean_Treg, ModuleScore_mean_Tfh, ..., ModuleScore_sum_Treg, ...
#' so every column of one summary shares the prefix "<prefix><summary>_".
#'
#' @param object Seurat object to score (the one passed to the pipeline).
#' @param markers Named list cell type -> genes.
#' @param summaries Any of "mean", "sum", "median", "sd".
#' @param method "seurat" or "ucell" (see add_marker_module_scores()).
#' @param ... Passed to the scoring function (e.g. ncores, seed).
metric_module_scores <- function(object, markers,
                                 summaries = c("mean", "sum"),
                                 prefix = "ModuleScore_",
                                 method = c("seurat", "ucell"), ...) {
  method <- match.arg(method)
  force(object); force(markers); force(summaries); force(prefix)
  score_args <- list(...)
  node_metric(function(metadata) {
    scored <- do.call(add_marker_module_scores,
                      c(list(object, markers, prefix = prefix, method = method),
                        score_args))
    cols <- intersect(paste0(prefix, names(markers)), colnames(scored[[]]))
    if (!length(cols)) {
      warning("No module scores could be computed.", call. = FALSE)
      return(function(cells, node) list())
    }
    # align scores to the pipeline's metadata rows, then reuse the summariser
    scores <- scored[[]][rownames(metadata), cols, drop = FALSE]
    summarise <- metric_summary_stats(cols, summaries)(scores)
    
    # metric_summary_stats() names columns <col>_<summary>, one cell type at a
    # time; rename to <prefix><summary>_<cell type> and group by summary
    cell_types <- substring(cols, nchar(prefix) + 1L)
    by_type    <- unlist(lapply(cell_types, function(ct) paste0(prefix, summaries, "_", ct)))
    by_summary <- unlist(lapply(summaries, function(sm) paste0(prefix, sm, "_", cell_types)))
    function(cells, node) {
      out <- stats::setNames(summarise(cells, node), by_type)
      out[by_summary]
    }
  })
}


# ---- default metric set ----------------------------------------------------------

#' Default node metrics: everything the original node-level functions produced
#'
#' Covers compute_node_properties(), compute_node_cycle_counts(),
#' compute_node_metadata_counts() and compute_split_cycle_properties(), plus
#' module score means. Optional metrics are only included when their columns
#' exist in the object, so the same call works across objects.
#'
#' @param object Seurat object (used to check columns and read attributes).
#' @param count_cols Required. Categorical columns to count per node; pass
#'   character() for none.
#' @param cycle_col Cell-cycle state column.
#' @param donor_col Donor column, or NULL. When present, also stratifies the
#'   split permutations by donor.
#' @param condition_col Condition column, or NULL.
#' @param phase_levels Phases for the phase summary and splits. Defaults to the
#'   object's "atlas_state_phase_levels" attribute, else cell_cycle_state_levels().
#' @param signature_cols Numeric columns to summarise (mean/median/sd). Defaults
#'   to the object's "atlas_state_signature_columns" attribute.
#' @param n_permutations,seed Passed to metric_split_cycle(); n_permutations = 0
#'   keeps the observed association but skips the (slow) permutation null.
#' @param markers Named list cell type -> genes, or NULL to skip module scores.
#' @param module_score_summaries Node summaries of each module score.
#' @param module_score_method "seurat" or "ucell".
#' @param module_score_args List of extra arguments for the scoring function
#'   (e.g. list(ncores = 8)).
#' @param module_score_prefix Prefix of the module score columns.
#' @returns Named list of node_metric() objects for analyze_state_hierarchy().
#'   Add, drop or reorder entries like any list.
default_node_metrics <- function(
    object,
    count_cols,
    cycle_col = "cell_cycle_state",
    donor_col = NULL,
    condition_col = NULL,
    phase_levels = attr(object, "atlas_state_phase_levels"),
    signature_cols = attr(object, "atlas_state_signature_columns"),
    n_permutations = 200,
    seed = 1,
    markers = NULL,
    module_score_summaries = c("mean", "sum"),
    module_score_method = c("seurat", "ucell"),
    module_score_args = list(),
    module_score_prefix = "ModuleScore_") {
  module_score_method <- match.arg(module_score_method)
  if (missing(count_cols)) {
    stop("count_cols is required; use character() for no count columns.", call. = FALSE)
  }
  if (!is.character(count_cols)) stop("count_cols must be a character vector.", call. = FALSE)
  md  <- object[[]]
  has <- function(col) !is.null(col) && col %in% colnames(md)
  
  if (!has(cycle_col)) {
    stop("cycle_col '", cycle_col, "' was not found in Seurat metadata.", call. = FALSE)
  }
  if (is.null(phase_levels)) phase_levels <- cell_cycle_state_levels()
  signature_cols <- intersect(signature_cols, colnames(md))
  absent <- setdiff(count_cols, colnames(md))
  if (length(absent)) {
    warning("count_cols not found and skipped: ", paste(absent, collapse = ", "),
            call. = FALSE)
  }
  count_cols     <- Filter(has, count_cols)
  
  c(
    # compute_node_properties()
    list(phase = metric_phase_summary(cycle_col, phase_levels)),
    if (has(donor_col))         list(donors     = metric_donors(donor_col)),
    if (has(condition_col))     list(conditions = metric_conditions(condition_col)),
    if (length(signature_cols)) list(signatures = metric_summary_stats(signature_cols)),
    
    # compute_node_cycle_counts()
    list(cycle_counts = metric_cycle_counts(cycle_col, cell_cycle_state_levels())),
    
    # compute_node_metadata_counts(), one per count column
    stats::setNames(lapply(count_cols, metric_value_counts),
                    paste0("counts_", count_cols)),
    
    # compute_split_cycle_properties(), permutations stratified by donor
    list(splits = metric_split_cycle(
      cycle_col, phase_levels,
      stratify_cols  = if (has(donor_col)) donor_col else character(),
      n_permutations = n_permutations, seed = seed)),
    
    # module score per cell type: ModuleScore_mean_<cell type>, ModuleScore_sum_<cell type>
    if (!is.null(markers)) list(module_scores = do.call(metric_module_scores, c(
      list(object, markers, summaries = module_score_summaries,
           prefix = module_score_prefix, method = module_score_method),
      module_score_args)))
  )
}


# ---- per-cell module scoring (used by metric_module_scores()) -------------------------------------

#' Add a module score per cell type from a marker list
#'
#' @param markers Named list cell type -> genes (e.g. marker_pipeline()$markers).
#' @param prefix Columns are named <prefix><cell type>.
#' @param method "seurat" (Seurat::AddModuleScore) or "ucell"
#'   (UCell::AddModuleScore_UCell).
#' @param ... Passed to the scoring function (e.g. seed, ncores).
add_marker_module_scores <- function(object, markers,
                                     prefix = "ModuleScore_",
                                     method = c("seurat", "ucell"), ...) {
  method <- match.arg(method)
  markers <- lapply(markers, intersect, rownames(object))
  empty <- lengths(markers) == 0
  if (any(empty)) {
    warning("No marker genes found in object for: ",
            paste(names(markers)[empty], collapse = ", "), call. = FALSE)
    markers <- markers[!empty]
  }
  if (!length(markers)) return(object)
  new <- paste0(prefix, names(markers))
  
  if (method == "ucell") {
    return(UCell::AddModuleScore_UCell(
      object, features = stats::setNames(markers, new), name = NULL, ...))
  }
  
  tmp <- "MS_TMP_"
  object <- Seurat::AddModuleScore(object, features = unname(markers),
                                   name = tmp, ...)
  old <- paste0(tmp, seq_along(markers))
  scores <- stats::setNames(object[[]][, old, drop = FALSE], new)
  for (col in old) object[[col]] <- NULL
  Seurat::AddMetaData(object, scores)
}