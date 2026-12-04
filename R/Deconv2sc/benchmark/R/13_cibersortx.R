# ---------------------------------------------------------------------------
# 13_cibersortx.R -- CIBERSORTx bridge
#
# CIBERSORTx is not an R package.  It runs on the Stanford web app or as a
# licensed Docker image, so this file is two halves with a manual step
# between them, exactly as in the BAL study (which also went through the web
# interface -- see vendor/BALbenchmark/Code/99_prepare_cibersortx3.R).
#
#   export_cibersortx_inputs()  ->  writes the two txt files it wants
#   [you run CIBERSORTx]
#   run_cibersortx()            ->  reads the downloaded results back in
#
# File format notes that cost people an afternoon:
#  * Tab-separated, no quotes, Unix line endings.
#  * The single-cell reference file has ONE HEADER ROW whose column names are
#    the CELL TYPE LABELS, repeated once per cell.  Barcodes do not appear.
#  * The first column header must be a literal gene-id name ("Gene"), and the
#    gene column is not allowed to contain duplicates.
#  * Mixture file: genes x samples, same gene id space.
# ---------------------------------------------------------------------------

#' Write the reference-sample and mixture files for CIBERSORTx.
#'
#' The reference file is what the web app's "Create Signature Matrix" module
#' consumes: genes x CELLS, tab separated, one header row whose entries are the
#' cell-state label repeated once per cell (barcodes never appear), first column
#' header a plain gene-id name.
#'
#' TWO THINGS THAT MATTER FOR THE WEB APP SPECIFICALLY
#'
#'  1. SIZE. The reference is one column per cell. At the pipeline's default
#'     atlas$max_cells_per_state of 2000 that is ~52,000 columns, and a text
#'     file of that shape runs to several hundred MB -- far past what the web
#'     app will accept. methods$CIBERSORTx$max_cells_per_state therefore caps
#'     the EXPORT independently of the atlas cap; 500 per state (~13,000 cells)
#'     is a reasonable starting point and CIBERSORTx's own documentation
#'     recommends downsampling the reference anyway. The written size is printed
#'     so you know before you try to upload.
#'
#'  2. GENE SPACE. CIBERSORTx selects its own signature genes by differential
#'     expression -- that is a core part of the method. Handing it the ~2,000
#'     gene marker subset the other methods use would make it select markers
#'     inside an already-filtered space, which is not what it is designed to do
#'     and makes its result harder to compare. With use_full_genes = TRUE
#'     (default) the driver passes an unsubset slice so CIBERSORTx sees the full
#'     shared transcriptome. Note this is a deliberate asymmetry with the other
#'     methods; record it alongside the results.
#'
#' @param sl atlas slice to export. The driver supplies an export-specific slice
#'   (own cell cap, no gene subset) when methods$CIBERSORTx$use_full_genes.
export_cibersortx_inputs <- function(bulk_counts, sl, cfg, resolution) {
  opt <- cfg$methods$CIBERSORTx
  dir <- file.path(opt$export_dir, resolution)
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)

  feat <- intersect(rownames(sl$counts), rownames(bulk_counts))

  # Reference: CPM so library-size differences between cells do not leak into
  # the signature; column names are the state labels.
  ref <- as.matrix(cpm(sl$counts[feat, , drop = FALSE]))
  colnames(ref) <- sl$meta$state
  ref <- round(ref, 3)
  ref <- ref[Matrix::rowSums(ref) > 0, , drop = FALSE]

  mix <- round(as.matrix(cpm(bulk_counts[feat, , drop = FALSE])), 3)

  f_ref <- file.path(dir, sprintf("%s_scRNA_ref.txt", resolution))
  f_mix <- file.path(dir, sprintf("%s_mixture.txt",   resolution))
  write_tsv_matrix(ref, f_ref, rowname = "Gene")
  write_tsv_matrix(mix, f_mix, rowname = "Gene")

  mb <- function(f) file.size(f) / 1024^2
  say(sprintf("CIBERSORTx[%s]: reference %d genes x %d cells (%d states) -> %.0f MB",
              resolution, nrow(ref), ncol(ref),
              dplyr::n_distinct(colnames(ref)), mb(f_ref)))
  say(sprintf("CIBERSORTx[%s]: mixture   %d genes x %d samples -> %.1f MB",
              resolution, nrow(mix), ncol(mix), mb(f_mix)))
  if (mb(f_ref) > (opt$warn_mb %||% 250))
    say("CIBERSORTx: the reference is large for a browser upload -- lower ",
        "methods$CIBERSORTx$max_cells_per_state (currently ",
        opt$max_cells_per_state %||% "unset", ") or use the Docker route.")

  cmd <- paste0(
    "docker run -v ", dir, ":/src/data -v ", dir, "/out:/src/outdir ",
    "cibersortx/fractions --username <EMAIL> --token <TOKEN> ",
    "--single_cell TRUE --refsample ", basename(f_ref),
    " --mixture ", basename(f_mix),
    " --fraction 0 --rmbatchSmode TRUE --perm 100 --verbose TRUE")
  writeLines(cmd, file.path(dir, "RUN_CIBERSORTX.sh"))

  # the web app is a two-step flow, not one upload
  writeLines(c(
    "CIBERSORTx web app (cibersortx.stanford.edu) -- two separate modules:",
    "",
    sprintf("1. Create Signature Matrix"),
    sprintf("     file type : Single cell reference sample"),
    sprintf("     upload    : %s", basename(f_ref)),
    sprintf("     -> download the resulting signature matrix (CIBERSORTx_sigmatrix*.txt)"),
    "",
    sprintf("2. Impute Cell Fractions"),
    sprintf("     signature : the matrix from step 1"),
    sprintf("     mixture   : %s", basename(f_mix)),
    sprintf("     options   : disable quantile normalisation (RNA-seq input)"),
    sprintf("     -> download CIBERSORTx_Results.txt"),
    "",
    sprintf("3. Put CIBERSORTx_Results.txt in:"),
    sprintf("     %s", file.path(opt$results_dir, resolution)),
    sprintf("   then rerun:  Rscript run_benchmark.R --stage collect"),
    "",
    "Docker alternative (one step, needs a licence token): RUN_CIBERSORTX.sh"
  ), file.path(dir, "WEB_APP_STEPS.txt"))

  say("CIBERSORTx[", resolution, "]: see ", file.path(dir, "WEB_APP_STEPS.txt"))
  invisible(list(ref = f_ref, mixture = f_mix, dir = dir))
}

#' Read a downloaded CIBERSORTx results table back into the standard contract.
run_cibersortx <- function(bulk_counts, sl, cfg, resolution) {
  t0  <- Sys.time()
  dir <- file.path(cfg$methods$CIBERSORTx$results_dir, resolution)
  hit <- list.files(dir, pattern = "CIBERSORTx.*\\.(txt|csv|tsv)$",
                    full.names = TRUE, ignore.case = TRUE)
  if (!length(hit)) {
    say("CIBERSORTx[", resolution, "]: no results found in ", dir, " -- skipping. ",
        "Run export_cibersortx_inputs() first.")
    return(NULL)
  }
  f   <- hit[1]
  say("CIBERSORTx[", resolution, "]: reading ", basename(f))
  sep <- if (grepl("\\.csv$", f, ignore.case = TRUE)) "," else "\t"
  df  <- utils::read.delim(f, sep = sep, header = TRUE, check.names = FALSE,
                           stringsAsFactors = FALSE)

  rn <- df[[1]]; df <- df[, -1, drop = FALSE]
  # CIBERSORTx appends diagnostics that are not cell types
  drop <- c("P-value", "Correlation", "RMSE", "Absolute score (sig.score)")
  df   <- df[, !colnames(df) %in% drop, drop = FALSE]
  m    <- as.matrix(df); rownames(m) <- rn       # samples x states

  list(method = "CIBERSORTx", resolution = resolution,
       props  = as_abundance(m, samples = colnames(bulk_counts),
                             method = "CIBERSORTx"),
       draws = NULL, native_bulk = NULL, extra = NULL,
       runtime = as.numeric(difftime(Sys.time(), t0, units = "secs")))
}
