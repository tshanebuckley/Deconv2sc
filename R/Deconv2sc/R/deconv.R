# Wrapper to run the deconvolution itself generating the cell proportion matrix which
# is part of an R 'deconvolution' object.
# Excludes options to simplify the function signature with a focus on setting defaults that generalize
# well across multiple bulk datasets.
# Optionally save the cell marker object as an RDS file.
# Also includes an option to save the updates markers when matching sc to bulk data.
deconvolve <- function(
  cell_markers,
  bulk_data_dir,
  path = NA,
  file.name = "deconv.rds",
  comp_amount = 1,
  group_comp_amount = 0,
  convert_bulk = "none",
  # Signature-space and averaging controls, exposed because they have to change
  # for pseudo-bulk: cellGeometry's own pseudo-bulk runs use use_filter = FALSE
  # and arith_mean = TRUE (arith_mean is the setting the build_cell_markers()
  # comment flags as the pseudo-bulk case). Defaults below are unchanged from
  # the previous hardcoded values, so existing callers behave identically.
  count_space = TRUE,
  weight_method = "equal",
  use_filter = TRUE,
  arith_mean = FALSE,
  lambda = NULL,
  nfolds = 10,
  check_comp = TRUE,
  npass = 1,
  outlier_method = "cooks",
  outlier_cutoff = 1,
  outlier_quantile = 0.9,
  verbose = TRUE
) {
  # log some running info
  print(paste0(
    "Executing from directory: ",
    getwd()
  ))
  print(paste0(
    "Targeting bulk data in: ",
    bulk_data_dir
  ))
  print(paste0(
    "Targeting cell markers in: ",
    cell_markers
  ))

  # load the cell markers RDS file
  cell.markers <- readRDS(cell_markers)
  # load the bulk data (should be saved as a parquet file)
  bulk.data <- load_bulk_rnaseq(bulk_data_dir)

  # log how long deconvolution took to run:
  start_time <- Sys.time()
  print("Deconvolution starting...")

  # Ensure time prints even if the function fails
  on.exit({
    log_runtime(
      message = "Deconvolution finished.",
      start_time = start_time
    )
  })

  missing_genes <- setdiff(
    unlist(cell.markers$geneset),
    rownames(bulk.data)
  )
  num_missing <- length(missing_genes)

  print(
    paste0(
      "Number of genes missing between single cell and bulk data: ",
      num_missing,
      "."
    )
  )

  # update the markers to confirm matching to the current bulk dataset,
  # keeping the signature's own gene set (see sync_markers_to_bulk())
  updated.markers <- sync_markers_to_bulk(cell.markers, bulk.data)

  missing_genes <- setdiff(
    unlist(updated.markers$geneset),
    rownames(bulk.data)
  )
  num_missing <- length(missing_genes)

  stopifnot("The single cell and bulk markers could not be consolidated before deconvolution." = num_missing == 0)

  print("Markers synced between the single cell and bulk datasets.")

  # run the deconvolution
  fit <- cellGeometry::deconvolute(
    mk = updated.markers,
    test = bulk.data,
    # default to expecting the data as the raw counts without preemptive log2 transform (typical cellGeometry default)
    logged_bulk = FALSE,
    count_space = count_space,
    # default to not perform any compensation (typical cellGeometry default)
    comp_amount = comp_amount,
    group_comp_amount = group_comp_amount,
    # default to not weight any genes, though this may be a good feature to include
    weights = NULL,
    weight_method = weight_method,
    # compensation: keep TRUE; it is an important cellGeometry feature
    # (prevents negative cell proportion projections)
    adjust_comp = TRUE,
    # cellGeometry default uses the denoised signature matrix; set FALSE for pseudo-bulk
    use_filter = use_filter,
    # mostly for pseudo-bulk simulations; set TRUE when deconvoluting pseudo-bulk
    arith_mean = arith_mean,
    # leave as the cellGeometry default of FALSE/"none": it would not make sense
    # to scale the bulk data to an atlas
    convert_bulk = convert_bulk,
    # L2 regularisation of the ridge regression for subclass deconvolution
    # (default NULL, as in cellGeometry)
    lambda = lambda,
    # below is noted as experimental so we will not use it (typical cellGeometry default)
    cv_lambda = FALSE,
    # keep the default of 10
    nfolds = nfolds,
    # same defaults as cellGeometry, this is usually set to TRUE when testing for a best comp amount
    # currently we are using 1, the default
    check_comp = check_comp,
    # default to 1 for simplicity (same as cellGeometry default)
    npass = npass,
    # we will use cook's distance as our default method
    outlier_method = outlier_method,
    outlier_cutoff = outlier_cutoff,
    # use the same default as cellGeometry
    outlier_quantile = outlier_quantile,
    # default to TRUE
    verbose = verbose
  )

  if (!is.null(path) && !dir.exists(path)) {
    dir.create(path, recursive = TRUE)
  }

  # potentially save the deconvolution results
  if (maybe_save_rds(
    path = path,
    file.name = file.name,
    data = fit
  )) {
    # also save this as a csv for ease of use
    maybe_save_csv(
      path = path,
      file.name = "cell_counts.csv",
      data = fit$subclass$output
    )
    # and also a rounded version
    rounded <- load_cell_counts(
      paste0(
        path, "/", file.name
      )
    ) %>% column_to_rownames(var = "SID")
    maybe_save_csv(
      path = path,
      file.name = "cell_counts_rounded.csv",
      data = rounded
    )
  }
  # potentially save the updated markers alongside the deconvolution results
  if (maybe_save_rds(
    path = path,
    file.name = "markers.rds",
    data = updated.markers
  )) {
    # also save the cell types in this markers file for ease of access
    maybe_save_yaml(
      path = path,
      file.name = "cell_types.yaml",
      data = updated.markers$genemeans_filtered %>%
        colnames() %>%
        unique()
    )
  }
  # return the result
  return(
    fit
  )
}


#' Restrict a cellMarkers object's gene set to the genes present in a bulk matrix
#'
#' cellGeometry::updateMarkers(object, bulkdata = ...) reselects the marker
#' genes from scratch (its own top genes per subclass), which silently discards
#' a gene set chosen afterwards, e.g. by marker_pipeline()/apply_marker_set().
#' This keeps exactly the object's current gene set, minus genes absent from
#' the bulk, so a trimmed signature reaches deconvolute() as built.
#' @param mk 'cellMarkers' object
#' @param bulk bulk matrix with gene symbols as row names
#' @returns the updated 'cellMarkers' object
sync_markers_to_bulk <- function(mk, bulk) {
  keep <- intersect(unique(unlist(mk$geneset)), rownames(bulk))
  if (!length(keep)) stop("no signature gene is present in the bulk data")
  out <- cellGeometry::updateMarkers(mk,
    add_gene = keep, verbose = FALSE,
    remove_gene = setdiff(rownames(mk$genemeans), keep)
  )
  stopifnot(
    "sync_markers_to_bulk() did not keep the signature's gene set" =
      setequal(unique(unlist(out$geneset)), keep)
  )
  out
}
