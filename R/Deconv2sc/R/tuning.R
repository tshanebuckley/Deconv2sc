# Method to generate pseudo-bulk data from the single-cell atlas.
generate_pseudo_bulk = function(
    cell_markers,
    atlas_dir,
    n_samples = 25,
    times = 3,
    seed = NA,
    noise = FALSE, # noise may be FALSE, TRUE, log, sqrt, shift
    method = "dirichlet",
    alpha = 1,
    path = NA,
    file.name = NA,
    mkdir = FALSE,
    sd = \(n) {
      s = 0
      if (is.logical(n) && n) {
        s = 100
      } else if (!is.logical(n)) {
        s = switch(
          n,
          "sqrt"  = 100,
          "log" = 0.1,
          "shift" = 0.5
        )
      }
      return(
        s
      )
    },
    p = \(n) {
      p = 0
      if (n == "shift") {
        p = 0.5
      }
      return(
        p
      )
    }
) {
  # save the current seed if one exists
  current_seed = NA
  if (exists(".Random.seed", envir = .GlobalEnv)) {
    current_seed <- get(".Random.seed", envir = .GlobalEnv)
  }
  # potentially set the seed
  if (!is.na(seed) & is.integer(seed)) {
    set.seed(seed)
  }
  # Ensure we clear the set seed even if the function fails
  on.exit({
    # clear any seeds
    if (anyNA(current_seed)) {
      rm(.Random.seed, envir=globalenv())
      # reset the seed state
    } else {
      .Random.seed <- current_seed
    }
  })
  # load the cell markers RDS file
  cell.markers = readRDS(cell_markers)
  # load the raw atlas data
  atlas = load_sc_data(atlas_dir)
  # generate the pseudo-bulk counts
  sim_counts = cellGeometry::generate_samples(
    cell.markers,
    n_samples
  )
  # generate the pseudo-bulk samples
  sim_bulk = cellGeometry::simulate_bulk(
    atlas$features,
    samples = sim_counts,
    subclass = atlas$annotations,
    times = times,
    method = method,
    alpha = alpha
  )
  # potentially apply noise to the pseudo-bulk data
  s = sd
  if (is.function(s)) {
    s = s(noise)
  }
  prop = p
  if (is.function(prop)) {
    prop = prop(noise)
  }
  if (is.logical(noise)) {
    if (noise) {
      sim_bulk = cellGeometry::add_noise(sim_bulk, s)
    }
  } else {
    sim_bulk = switch(
      noise,
      "sqrt"  = cellGeometry::sqrt_noise(sim_bulk, s),
      "log" = cellGeometry::log_noise(sim_bulk, s),
      "shift" = cellGeometry::shift_noise(sim_bulk, s, prop)
    )
  }
  # create the pseudo-bulk object
  pseudo_bulk = list(
    sim.bulk = sim_bulk,
    sim.counts = sim_counts,
    times = times,
    method = method,
    alpha = alpha,
    noise = as.character(noise),
    sd = s,
    p = prop
  )
  # potentially save out the pseudo-bulk to a file
  maybe_save_rds(
    path = path,
    file.name = file.name,
    data = pseudo_bulk,
    mkdir = mkdir
  )
  # return the pseudo-bulk data
  return(
    pseudo_bulk
  )
}

# Convenience function to extract the top parameters from the
# run of deconvolution tuning.
extract_tuning_params = function(tuning.results, metric, param.names) {
  # have to get the column name to filter by as these don't match the method field inputs
  # specifically, the issue is "pearson".
  metric.col = switch(
    metric,
    "RMSE"  = metric,
    "Rsq" = metric,
    "resvar" = metric,
    "pearson" = "pearson.rsq"
  )
  ret.val = tuning.results %>%
    slice_max(order_by = !!sym(metric.col), n = 1) %>%
    select(all_of(param.names)) %>%
    as.list
  return(
    ret.val
  )
}

# Tunes the signature matrix on pseudo-bulk data.
tune_signature_matrix = function(
    cell_markers,
    pseudo_bulk,
    parameters,
    path = NA,
    file.name = NA,
    mkdir = FALSE,
    metric = "pearson",
    # method = "top", # default to top => best overall of the combinations
    cores = NA,
    verbose = TRUE
) {
  # get the number of cores to use for tuning
  n.cores = get_cores(cores)
  # load the default cell markers object generated
  cell.markers = readRDS(cell_markers)
  # load the pseudo-bulk object previously created
  pseudo.bulk = readRDS(pseudo_bulk)
  # load the parameters file
  test.params = yaml::read_yaml(parameters)
  
  # log how long deconvolution took to run:
  start_time <- Sys.time()
  print("Starting signature matrix tuning...")
  
  # Ensure time prints even if the function fails
  on.exit({
    log_runtime(
      message = "Signature matrix tuning finished.",
      start_time = start_time
    )
  })
  
  # run the tuning
  tuning = cellGeometry::tune_deconv(
    cell.markers,
    pseudo.bulk$sim.bulk,
    pseudo.bulk$sim.counts * pseudo.bulk$times,
    grid = test.params,
    use_filter = FALSE,
    arith_mean = TRUE,
    metric = metric,
    method = "top",
    cores = n.cores,
    verbose = verbose
  )
  
  # extract the best parameters from the method suggested
  ret.val = list(
    tuning = tuning,
    params = extract_tuning_params(
      tuning,
      metric,
      names(test.params)
    )
  )
  
  # potentially save out the tuning results to a file
  maybe_save_rds(
    path = path,
    file.name = file.name,
    data = ret.val,
    mkdir = mkdir
  )
  
  # return the tuning results data
  return(
    ret.val
  )
}

# Method to apply the tuning to the signature matrix after tuning with
# pseudo-bulk data generated from our atlas.
apply_signature_matrix_tuning = function(
    cell_markers,
    tuning,
    path = NA,
    file.name = NA,
    mkdir = FALSE,
    verbose = TRUE
) {
  # load the original cell markers
  cell.markers = readRDS(cell_markers)
  # load the tuning params
  tuning.results = readRDS(tuning)
  # update the signature matrix
  tuned.matrix = cellGeometry::updateMarkers(
    cell.markers,
    nsubclass = tuning.results$params$nsubclass,
    expfilter = tuning.results$params$expfilter
  )
  # potentially save the new signature matrix
  maybe_save_rds(
    path = path,
    file.name = file.name,
    data = tuned.matrix,
    mkdir = mkdir
  )
  return(
    tuned.matrix
  )
}

# Function to tune the deconvolution parameters on real data.
tune_deconvolution = function(
    cell_markers,
    real_bulk,
    parameters,
    metric = "pearson",
    # method = "top", # default to top => best overall of the combinations
    cores = NA
) {
  # load the cell markers RDS file
  cell.markers = readRDS(cell_markers)
  # load the bulk data (should be saved as a parquet file)
  bulk.data = load_bulk_rnaseq(bulk_data_dir)
  # load the tuning parameters for deconvolution
  tune_params = yaml::read_yaml(parameters)
  # log how long deconvolution took to run:
  start_time <- Sys.time()
  print("Deconvolution tuning starting...")
  
  # Ensure time prints even if the function fails
  on.exit({
    log_runtime(
      message = "Deconvolution tuning finished.",
      start_time = start_time
    )
  })
  
  missing_genes <- setdiff(
    unlist(cell.markers$geneset),
    rownames(bulk.data)
  )
  num_missing = length(missing_genes)
  
  print(
    paste0(
      "Number of genes missing between single cell and bulk data: ",
      num_missing,
      "."
    )
  )
  
  # update the markers to confirm matching to the current bulk dataset
  updated.markers = cellGeometry::updateMarkers(
    object = cell.markers,
    bulkdata = bulk.data
  )
  
  missing_genes <- setdiff(
    unlist(updated.markers$geneset),
    rownames(bulk.data)
  )
  num_missing = length(missing_genes)
  
  stopifnot("The single cell and bulk markers could not be consolidated before deconvolution." = num_missing == 0)
  
  print("Markers synced between the single cell and bulk datasets.")
}