# Convenience function to write our matrices to a parquet file.
save_matrix_as_parquet <- function(mat, file_path) {
  # Convert to data frame, preserving row names as a column
  df <- as.data.frame(mat)
  df <- cbind(.rownames = rownames(mat), df) # add row names as first column
  # Write to parquet
  arrow::write_parquet(df, file_path)
}

# Convenience function to read our matrices from a parquet file.
load_matrix_from_parquet <- function(file_path) {
  # Read parquet
  df_loaded <- as.data.frame(arrow::read_parquet(file_path))

  # Restore row names and drop the helper column
  rownames(df_loaded) <- df_loaded$.rownames
  df_loaded$.rownames <- NULL

  return(
    as.matrix(df_loaded)
  )
}

# Convenience function to write our named character vectors to a parquet file.
save_namedCharVec_to_parquet <- function(vec, file_path) {
  # Store as two-column data frame (more robust for long vectors)
  df <- data.frame(
    .names = names(vec),
    .values = unname(vec),
    stringsAsFactors = FALSE
  )
  # write to file
  arrow::write_parquet(df, file_path)
}

# Convenience function to read our named character vectors from a parquet file.
load_namedCharVec_from_parquet <- function(file_path) {
  # Load back
  df_loaded <- as.data.frame(arrow::read_parquet(file_path))
  # Convert back to named character vector
  vec_loaded <- setNames(df_loaded$.values, df_loaded$.names)
  return(
    vec_loaded
  )
}

# Convenience function to ready a data and generate a seurat rds file.
generate_seurat <- function(
  dir,
  counts.file = "counts.csv",
  annotations.file = "annotations.csv",
  file.name = NA
) {
  counts.path <- paste0(
    dir,
    "/",
    counts.file
  )
  annotations.path <- paste0(
    dir,
    "/",
    annotations.file
  )
  # Counts matrix (Rows = Genes, Columns = Cells)
  counts <- read.csv(
    counts.path,
    row.names = 1,
    header = TRUE
  )
  # Annotations/Metadata (Rows = Cells, Columns = Metadata variables)
  annotations <- read.csv(
    annotations.path,
    row.names = 1,
    header = TRUE
  )
  seurat_obj <- Seurat::CreateSeuratObject(
    counts = as.matrix(counts),
    meta.data = annotations
  )
  if (!is.na(file.name)) {
    saveRDS(
      seurat_obj,
      paste0(
        dir,
        "/",
        file.name
      )
    )
  }
  return(
    seurat_obj
  )
}

# Takes a seurat object and converts it to a a list of just
# the SC matrix and annotations expected a input to signature matrix building.
# Also allows a file parameter as input for saving these as
# individual files in the same folder.
seurat_to_build_input <- function(
  seurat.rds,
  annotations,
  assay = "RNA",
  layer = "counts",
  filters.file = NA,
  path = NA,
  folder.name = NA,
  mkdir = FALSE
) {
  # load the seurat object saved as an RDS file
  seurat.object <- seurat.rds
  if (!is(seurat.object, "Seurat")) {
    seurat.object <- readRDS(seurat.rds)
  }
  # potentially filter the seurat object
  if (!is.na(filters.file)) {
    # load the filters from a yaml file
    filters <- yaml::read_yaml(filters.file)
    for (filter in names(filters)) {
      seurat.object <- subset(
        x = seurat.object,
        subset = !!sym(filter) %in% filters[[filter]]
      )
    }
  }
  # extract the data
  counts.matrix <- as.matrix(
    seurat.object@assays[[assay]][layer]
  )
  cell.type.annotations <- as.character(
    Seurat::FetchData(
      object = seurat.object,
      vars = c(annotations)
    ) %>% deframe()
  )
  names(cell.type.annotations) <- Seurat::Cells(seurat.object)
  if (!is.na(path) && !is.na(folder.name)) {
    # ensure the target directory exists
    if (!dir.exists(path) && !mkdir) {
      stop(
        paste0(
          "Path '",
          path,
          "' does not exist."
        )
      )
    } else if (mkdir) {
      print(
        paste0(
          "Creating parent path: ",
          path
        )
      )
      dir.create(path, recursive = TRUE)
    }
    # create the output directory
    out_path <- paste0(
      path, "/", folder.name
    )
    if (!dir.exists(out_path)) {
      dir.create(out_path, recursive = TRUE)
    }
    # save the files
    save_matrix_as_parquet(
      mat = counts.matrix,
      file_path = paste0(
        out_path,
        "/features.parquet"
      )
    )
    save_namedCharVec_to_parquet(
      vec = cell.type.annotations,
      file_path = paste0(
        out_path,
        "/annotations.parquet"
      )
    )
  } else {
    print(
      "Path and/or folder name not specified: Not saving files..."
    )
  }
  return(
    list(
      "features" = counts.matrix,
      "annotations" = cell.type.annotations
    )
  )
}

# Method to load the single-cell matrix data from a target
# folder.
load_sc_matrix <- function(dir) {
  return(
    load_matrix_from_parquet(
      paste0(
        dir,
        "/features.parquet"
      )
    )
  )
}

# Method to load the single-cell annotations from a target
# folder.
load_sc_annotation <- function(dir) {
  return(
    load_namedCharVec_from_parquet(
      paste0(
        dir,
        "/annotations.parquet"
      )
    )
  )
}

# Method to load the single-cell matrix and annotations
# from a target folder.
load_sc_data <- function(dir) {
  return(
    list(
      "features" = load_sc_matrix(dir),
      "annotations" = load_sc_annotation(dir)
    )
  )
}

# Function using some wrapper logic to optionally save a file.
# Must provide the saving method.
maybe_save_file <- function(path = NA, file.name = NA, data, func, mkdir = FALSE) {
  if (!is.na(path) && !is.na(file.name)) {
    # ensure the target directory exists
    if (!dir.exists(path) && !mkdir) {
      stop(
        paste0(
          "Path '",
          path,
          "' does not exist."
        )
      )
    } else if (mkdir) {
      print(
        paste0(
          "Creating parent path: ",
          path
        )
      )
      dir.create(path, recursive = TRUE)
    }
    # create the output directory if it does not exist
    out_path <- paste0(
      path, "/", file.name
    )
    base_path <- dirname(out_path)
    if (!dir.exists(base_path)) {
      dir.create(base_path, recursive = TRUE)
    }
    # save the files
    func(
      data,
      out_path
    )
    return(
      TRUE
    )
  } else {
    print(
      "Path and/or folder name not specified: Not saving files..."
    )
    return(
      FALSE
    )
  }
}

# Helper function to conditionally save an RDS file if a path and file name are provided.
maybe_save_rds <- function(path = NA, file.name = NA, data, mkdir = FALSE) {
  return(
    maybe_save_file(
      path = path,
      file.name = file.name,
      data = data,
      func = \(x, file) {
        saveRDS(
          x,
          file
        )
      },
      mkdir = mkdir
    )
  )
}

# Helper function to conditionally save a csv file if a path and file name are provided.
maybe_save_csv <- function(path = NA, file.name = NA, data, mkdir = FALSE) {
  return(
    maybe_save_file(
      path = path,
      file.name = file.name,
      data = data,
      func = \(x, file) {
        write.csv(
          x,
          file
        )
      },
      mkdir = mkdir
    )
  )
}

# Helper function to conditionally save a yaml file if a path and file name are provided.
maybe_save_yaml <- function(path = NA, file.name = NA, data, mkdir = FALSE) {
  return(
    maybe_save_file(
      path = path,
      file.name = file.name,
      data = data,
      func = \(x, file) {
        yaml::write_yaml(
          x,
          file
        )
      },
      mkdir = mkdir
    )
  )
}

# Helper function to print out the runtime of the function
log_runtime <- function(message, start_time, end_time = NULL) {
  end.time <- end_time
  if (is.null(end.time)) {
    end.time <- Sys.time()
  }

  # 1. Get total duration strictly in seconds
  seconds <- as.numeric(difftime(end.time, start_time, units = "secs"))

  # 2. Determine the scale, unit label, and round appropriately
  if (seconds >= 86400) { # 24 hours * 60 mins * 60 secs
    val <- seconds / 86400
    unit <- "days"
    rounded <- round(val, 2) # Show 2 decimals for days
  } else if (seconds >= 3600) { # 60 mins * 60 secs
    val <- seconds / 3600
    unit <- "hours"
    rounded <- round(val, 2) # Show 2 decimals for hours
  } else if (seconds >= 60) {
    val <- seconds / 60
    unit <- "minutes"
    rounded <- round(val, 1) # Show 1 decimal for minutes
  } else {
    val <- seconds
    unit <- "seconds"
    rounded <- round(val, 1) # Show 1 decimal for seconds
  }

  # 3. Construct your custom message string
  message_string <- sprintf("%s It took %s %s to run.", message, rounded, unit)
  print(message_string)
}

# Simpler helper function to load bulk RNA-seq data.
# Set up to simply provide a directory and is expecting the file name to be
# standardized to a csv named "counts.csv".
# NOTE: this at least works for the first 4 bulk datasets we are testing.
load_bulk_rnaseq <- function(dir, file_name = "counts.csv") {
  bulk.data <- read.table(
    paste0(
      dir,
      "/",
      file_name
    ),
    header = TRUE,
    sep = ",",
    row.names = "X"
  )
  return(
    bulk.data
  )
}

# Convenience function to save the bulk data with the same formatting
# as it was loaded.
save_bulk_rnaseq <- function(data, dir, file_name = "counts.csv") {
  write.table(
    data %>% rownames_to_column(var = "X"),
    file = paste0(
      dir,
      "/",
      file_name
    ),
    sep = ",",
    row.names = FALSE
  )
}

# Convenience function to get the number of cores or
# default to the available number of cores if NA is provided.
get_cores <- function(cores) {
  n.cores <- as.integer(parallelly::availableCores())
  if (!is.na(cores)) {
    n.cores <- cores
  }
  return(
    n.cores
  )
}

# Loads the cell count results from the cellGeometry deconvolution. By default,
# counts will be rounded to integers. This can be turned off by setting digits
# to NULL. If report.dir is set, any dropped columns will be reported.
load_cell_counts <- function(
  file.rds,
  sample_col = "SID",
  digits = 0,
  report.file = "cells_not_counted.txt",
  report.dir = NULL
) {
  # load the data, rounding to the given number of digits (typically 0)
  deconv <- readRDS(file.rds)$subclass$output %>%
    as.data.frame() %>%
    rownames_to_column(sample_col)


  if (!is.null(digits)) {
    deconv <- deconv %>%
      mutate(across(where(is.numeric), round, digits = 0))
  }

  all_cols <- colnames(deconv)

  # drop numeric columns that only contain zeros
  deconv <- deconv %>%
    select(-where(~ is.numeric(.x) && all(.x == 0, na.rm = TRUE)))

  # report if any columns were dropped
  dropped <- base::setdiff(all_cols, colnames(deconv))
  num_dropped <- length(dropped)
  dropped_text <- paste0(
    dropped,
    collapse = "\n"
  )
  if (num_dropped != 0) {
    cat(
      paste0(
        "Dropped ",
        num_dropped,
        " columns as their counts were all zero across samples:\n",
        dropped_text
      )
    )
    if (!is.null(report.dir)) {
      cat(
        dropped_text,
        file = paste0(
          report.dir, "/", report.file
        )
      )
    }
  }

  return(
    deconv
  )
}

# Reads the cell types from an RDS file containing a cellGeometry cellMarkers
# object by extracting these from the colnames of genemeans_filtered.
read_cell_types <- function(markers.file) {
  markers <- readRDS(markers.file)
  return(
    colnames(markers$genemeans_filtered)
  )
}

#' Convert log2(TPM/10 + 1) transformed expression data to cellGeometry's
#' expected linear TPM input scale.
#'
#' Reverses the log2(TPM/10 + 1) transform (the convention used by Tirosh-lineage
#' Smart-seq2 melanoma datasets, e.g. GSE72056, GSE115978) back to linear TPM,
#' validates the reversal by checking that per-cell sums land near 1e6 to match
#' cellGeometry's expected input convention.
#'
#' @param expr_matrix A genes x cells numeric matrix or data.frame, containing
#'   values on the original log2(TPM/10 + 1) scale.
#' @param tolerance Acceptable fractional deviation from 1e6 for the validation
#'   check on per-cell TPM sums (default 0.5, i.e. allows 5e5-1.5e6).
#' @param verbose Print diagnostic summaries during the process (default TRUE).
#'
#' @return A genes x cells matrix on the log2(TPM + 1) scale, ready for
#'   cellGeometry::cellMarkers().
#'
#' @examples
#' cellgeometry_input <- convert_log2tpm10_to_cellgeometry_scale(tpm_data)
convert_log2tpm10_to_cellgeometry_scale <- function(expr_matrix,
                                                    tolerance = 0.5,
                                                    verbose = TRUE) {
  # expr_matrix <- as.matrix(expr_matrix)

  if (verbose) {
    message("Input range: ", paste(round(range(expr_matrix, na.rm = TRUE), 2), collapse = " to "))
  }

  # Step 1: reverse log2(TPM/10 + 1) -> linear TPM
  tpm_linear <- (2^expr_matrix - 1) * 10

  # Step 2: validate — per-cell TPM sums should land near 1e6
  col_sums <- colSums(tpm_linear, na.rm = TRUE)
  median_sum <- median(col_sums, na.rm = TRUE)

  if (verbose) {
    message("Post-reversal per-cell sum summary:")
    print(summary(col_sums))
  }

  expected <- 1e6
  lower_bound <- expected * (1 - tolerance)
  upper_bound <- expected * (1 + tolerance)

  if (median_sum < lower_bound || median_sum > upper_bound) {
    warning(
      "Median per-cell sum (", round(median_sum), ") falls outside the expected ",
      "range for log2(TPM/10 + 1) reversal (", round(lower_bound), "-", round(upper_bound), "). ",
      "This may not be the correct source transform for this data -- verify before proceeding. ",
      "Consider trying the plain log2(TPM + 1) reversal instead: (2^expr_matrix) - 1"
    )
  } else if (verbose) {
    message(
      "Validation passed: median per-cell sum (", round(median_sum),
      ") is consistent with log2(TPM/10 + 1) as the source transform."
    )
  }

  # Step 3: re-apply log2(x + 1) to match cellGeometry's expected scale
  # Double-checked this step and removed it, should be the linear scale
  # cellgeometry_input <- log2(tpm_linear + 1)

  if (verbose) {
    message("Output range: ", paste(round(range(tpm_linear, na.rm = TRUE), 2), collapse = " to "))
  }

  return(
    tpm_linear
  )
}

# Convenience function just to parse/generate the name of the none file on merge.
# Used to default the name of the none file. The none merge file is generally used
# just to generate the UMAP of comparisson of the before/after merge to validate
# the use of merging method (usually qq-map merging).
parse_other_merge_file <- function(file.name, other) {
  return(
    paste0(
      tools::file_path_sans_ext(file.name),
      "_",
      other,
      ".",
      tools::file_ext(file.name)
    )
  )
}

# Otsu's method on values in [0, 1]: the cutoff that maximises the
# between-class variance of the two resulting groups.
otsu_cut <- function(x, nbins = 100) {
  x <- x[is.finite(x)]
  if (length(x) < 2 || length(unique(x)) < 2) {
    return(1)
  }
  h <- hist(x, breaks = seq(0, 1, length.out = nbins + 1), plot = FALSE)
  p <- h$counts / sum(h$counts)
  m <- h$mids
  w0 <- cumsum(p)
  w1 <- 1 - w0
  mu0 <- cumsum(p * m) / w0
  mu1 <- (sum(p * m) - cumsum(p * m)) / w1
  bv <- w0 * w1 * (mu0 - mu1)^2
  h$breaks[which.max(bv) + 1]
}

# Wrapper to run the build of the signature matrix (part of an R 'cell marker' object).
# Excludes options for subgroups and defaults number of cores to the max.
# Optionally save the cell marker object as an RDS file.
build_cell_markers <- function(
  sobj.file,
  label,
  path = NA,
  file.name = "markers.rds",
  filters.file = NA,
  bulkdata = NULL,
  nsubclass = 25,
  expfilter = 0.5,
  noisefilter = 2,
  noisefraction = 0.25,
  # not tunable; decided upfront. Default 1: this should be handled in atlas generation
  min_cells = 1,
  # TRUE instead of the package's default FALSE, so we tune to pseudo-bulk by default
  dual_mean = TRUE,
  meanFUN = "logmean",
  postFUN = NULL,
  verbose = TRUE,
  sliceMem = 16,
  assay = "RNA",
  layer = "counts",
  cores = NA,
  mkdir = FALSE
) {
  # default to using max number of cores
  n.cores <- get_cores(cores)

  # load the features and annotations (a path, or an already-loaded Seurat object)
  sobj <- if (inherits(sobj.file, "Seurat")) sobj.file else readRDS(sobj.file)

  # potentially filter the seurat object
  if (!is.na(filters.file)) {
    # load the filters from a yaml file
    filters <- yaml::read_yaml(filters.file)
    for (filter in names(filters)) {
      sobj <- subset(
        x = sobj,
        subset = !!sym(filter) %in% filters[[filter]]
      )
    }
  }
  # extract the counts, kept sparse: cellMarkers() takes a dgCMatrix directly and
  # gives an identical signature (checked on TCM); a dense copy of a large context
  # needs tens of GB (NSCLC: ~56k cells x ~71k genes = ~32 GB)
  counts.matrix <- SeuratObject::LayerData(sobj, assay = assay, layer = layer)

  cell.type.annotations <- Seurat::FetchData(
    object = sobj,
    vars = c(label)
  ) %>%
    rownames_to_column() %>%
    deframe()

  # log how long model building took to run:
  start_time <- Sys.time()

  # Ensure time prints even if the function fails
  on.exit({
    log_runtime(
      message = "Build finished.",
      start_time = start_time
    )
  })

  # run the signature matrix build
  signature.matrix <- cellGeometry::cellMarkers(
    scdata = counts.matrix,
    subclass = cell.type.annotations,
    bulkdata = bulkdata,
    nsubclass = nsubclass,
    expfilter = expfilter,
    noisefilter = noisefilter,
    noisefraction = noisefraction,
    min_cells = min_cells,
    dual_mean = dual_mean,
    meanFUN = meanFUN,
    postFUN = postFUN,
    verbose = TRUE,
    sliceMem = sliceMem,
    cores = n.cores
  )
  # potentially save the signature matrix of the build
  maybe_save_rds(
    path = path,
    file.name = file.name,
    data = signature.matrix,
    mkdir = mkdir
  )
  # return the result
  return(
    signature.matrix
  )
}
