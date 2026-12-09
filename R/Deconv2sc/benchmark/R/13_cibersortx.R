# ---------------------------------------------------------------------------
# 13_cibersortx.R -- CIBERSORTx through its web app
#
# WHY THE WEB APP. CIBERSORTx is closed source: Stanford provides it free for
# non-commercial use only, under a revocable licence, and the method is
# patented. There is no open-source release and no validated reimplementation
# (the licensed Docker image is the same closed binary). So the benchmark
# integrates the web app, cibersortx.stanford.edu, with one manual step:
#
#   --stage cibersortx   on its own, independent of prepare/method: writes,
#             per resolution, <export_dir>/<res>/<res>_scRNA_ref.txt,
#             <res>_mixture.txt and WEB_APP_STEPS.txt (exactly what to click)
#   [you]     run the two web-app modules and download the results table
#             anywhere; name it in config.yml:
#               methods$CIBERSORTx$results_files: {depth1: /path/..._Results.txt}
#   collect   import_cibersortx() reads that file, matches the cell-type names,
#             and writes fits/CIBERSORTx__<res>.rds like any other method; it
#             is then scored and plotted with the rest. A resolution with no
#             results file named is simply absent for CIBERSORTx.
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
export_cibersortx_inputs <- function(bulk_counts, sl, cfg, resolution, force = FALSE) {
  opt <- cfg$methods$CIBERSORTx
  dir <- file.path(opt$export_dir, resolution)
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  f_ref <- file.path(dir, sprintf("%s_scRNA_ref.txt", resolution))
  f_mix <- file.path(dir, sprintf("%s_mixture.txt",   resolution))
  if (!force && file.exists(f_ref) && file.exists(f_mix)) {
    say("CIBERSORTx[", resolution, "]: inputs already exported in ", dir, " (--force to rewrite)")
    return(invisible(list(ref = f_ref, mixture = f_mix, dir = dir)))
  }

  feat <- intersect(rownames(sl$counts), rownames(bulk_counts))

  # Reference: CPM so library-size differences between cells do not leak into
  # the signature; column names are the state labels.
  ref <- as.matrix(cpm(sl$counts[feat, , drop = FALSE]))
  colnames(ref) <- sl$meta$state
  ref <- round(ref, 3)
  ref <- ref[Matrix::rowSums(ref) > 0, , drop = FALSE]

  mix <- round(as.matrix(cpm(bulk_counts[feat, , drop = FALSE])), 3)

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
        opt$max_cells_per_state %||% "unset", ").")

  writeLines(c(
    sprintf("CIBERSORTx web app -- resolution '%s'", resolution),
    "(menu and option names as on the site when this was written)",
    "https://cibersortx.stanford.edu  (free account, non-commercial use)",
    "",
    "0. Menu > Upload Files: upload both files from this folder",
    sprintf("     %s   (%.0f MB)", basename(f_ref), mb(f_ref)),
    sprintf("     %s   (%.1f MB)", basename(f_mix), mb(f_mix)),
    "",
    "1. Menu > Run CIBERSORTx > 1. Create Signature Matrix",
    "     input type : scRNA-Seq",
    sprintf("     single cell reference matrix file : %s", basename(f_ref)),
    "     leave the other options at their defaults; Run",
    "     when the job finishes, its signature matrix appears in your files",
    "",
    "2. Menu > Run CIBERSORTx > 2. Impute Cell Fractions",
    "     signature matrix file : the CIBERSORTx_..._sigmatrix file from step 1",
    sprintf("     mixture file          : %s", basename(f_mix)),
    "     batch correction      : disabled for this pseudo-bulk (it is drawn from",
    "                             the same atlas, so there is no platform",
    "                             mismatch to correct); S-mode for real bulk",
    "     disable quantile normalization : yes (RNA-seq input)",
    "     permutations          : 100 (or 0 if you only need the fractions)",
    "     Run",
    "",
    "3. Download the results table (CIBERSORTx_Job<N>_Results.txt or .csv),",
    "   anywhere you like, and name it in the config:",
    sprintf("     %s", cfg$config_file),
    "       methods:",
    "         CIBERSORTx:",
    "           results_files:",
    sprintf("             %s: /path/to/CIBERSORTx_Job<N>_Results.txt", resolution),
    "",
    "4. Run collect:",
    sprintf("     Rscript run_benchmark.R --config %s --stage collect", cfg$config_file),
    "   CIBERSORTx then appears in the tables and figures. Point results_files",
    "   at a newer download (or overwrite the file) and collect re-imports it.",
    "",
    "Record the options you chose (batch correction, permutations) with the",
    "results: they change the estimates."
  ), file.path(dir, "WEB_APP_STEPS.txt"))

  say("CIBERSORTx[", resolution, "]: see ", file.path(dir, "WEB_APP_STEPS.txt"))
  invisible(list(ref = f_ref, mixture = f_mix, dir = dir))
}

#' Import a downloaded CIBERSORTx results table as a fit file.
#'
#' @param file  the results table named in methods$CIBERSORTx$results_files
#'   (.txt/.tsv tab-separated, or .csv). Re-imported whenever it is newer than
#'   the existing fit, or a different file is named.
#' @param states the truth state names for this resolution; the web app can
#'   mangle labels (spaces, dashes), so names are matched ignoring case and
#'   punctuation, and any that cannot be matched are reported.
#' @return the fit path, invisibly, or NULL when the file is missing
import_cibersortx <- function(file, resolution, fit_file, states = NULL, force = FALSE) {
  if (!file.exists(file)) {
    say("CIBERSORTx[", resolution, "]: WARNING results_files$", resolution,
        " not found: ", file, " -- skipped")
    return(invisible(NULL))
  }
  f <- file
  if (!force && file.exists(fit_file)) {
    old <- tryCatch(readRDS(fit_file)$source_file, error = function(e) NULL)
    if (identical(old, f) && file.mtime(fit_file) >= file.mtime(f)) {
      say("CIBERSORTx[", resolution, "]: ", basename(f), " already imported")
      return(invisible(fit_file))
    }
  }

  sep <- if (grepl("\\.csv$", f, ignore.case = TRUE)) "," else "\t"
  df  <- utils::read.delim(f, sep = sep, header = TRUE, check.names = FALSE,
                           stringsAsFactors = FALSE)
  rn <- as.character(df[[1]]); df <- df[, -1, drop = FALSE]
  # CIBERSORTx appends per-sample diagnostics that are not cell types
  diag <- c("P-value", "P.value", "Correlation", "RMSE", "Absolute score (sig.score)",
            "Absolute.score..sig.score.")
  df <- df[, !colnames(df) %in% diag, drop = FALSE]
  m  <- as.matrix(df); storage.mode(m) <- "double"; rownames(m) <- rn   # samples x states

  if (!is.null(states)) {
    key <- function(x) gsub("[^a-z0-9]", "", tolower(x))
    idx <- match(key(colnames(m)), key(states))
    if (anyNA(idx))
      say("CIBERSORTx[", resolution, "]: WARNING ", sum(is.na(idx)),
          " column(s) match no truth state and are dropped: ",
          paste(colnames(m)[is.na(idx)], collapse = ", "))
    m <- m[, !is.na(idx), drop = FALSE]
    colnames(m) <- states[idx[!is.na(idx)]]
    absent <- setdiff(states, colnames(m))
    if (length(absent))
      say("CIBERSORTx[", resolution, "]: WARNING ", length(absent),
          " truth state(s) missing from the results: ", paste(absent, collapse = ", "))
  }

  fit <- list(method = "CIBERSORTx", resolution = resolution,
              props  = as_abundance(t(m), samples = rn, method = "CIBERSORTx"),
              draws = NULL, native_bulk = NULL, extra = NULL,
              engine = "CIBERSORTx web app", source_file = f,
              runtime = NA_real_)
  dir.create(dirname(fit_file), showWarnings = FALSE, recursive = TRUE)
  saveRDS(fit, fit_file)
  say(sprintf("CIBERSORTx[%s]: imported %s -> %d states x %d samples",
              resolution, basename(f), nrow(fit$props), ncol(fit$props)))
  invisible(fit_file)
}
