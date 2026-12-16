#!/usr/bin/env Rscript
# summarise_run.R -- stack every context's tables into run-level files
#   Rscript summarise_run.R --params params.json --tables f1.tsv f2.csv ...
# writes: run_metrics_pooled.csv  run_label_summary.tsv
#         run_reference_summary.tsv  run_truth_spread.tsv  run_bulk_summary.tsv
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "_bootstrap.R"))

files <- getargs("--tables")
.stack <- function(pattern, reader) {
  f <- files[grepl(pattern, basename(files))]
  if (!length(f)) {
    return(NULL)
  }
  dplyr::bind_rows(lapply(f, function(x) dplyr::mutate(reader(x), dplyr::across(dplyr::everything(), as.character))))
}
rd_tsv <- function(x) readr::read_tsv(x, show_col_types = FALSE)
rd_csv <- function(x) readr::read_csv(x, show_col_types = FALSE)

out <- list(
  run_metrics_pooled.csv         = .stack("metrics_pooled_with_context\\.csv$", rd_csv),
  run_label_summary.tsv          = .stack("label_summary\\.tsv$", rd_tsv),
  run_bulk_summary.tsv           = .stack("bulk_summary\\.tsv$", rd_tsv),
  run_reference_summary.tsv      = .stack("reference_summary\\.tsv$", rd_tsv),
  run_truth_spread.tsv           = .stack("truth_spread\\.tsv$", rd_tsv)
)
for (nm in names(out)) {
  if (!is.null(out[[nm]])) {
    if (grepl("csv$", nm)) readr::write_csv(out[[nm]], nm) else readr::write_tsv(out[[nm]], nm)
    say("wrote ", nm, " (", nrow(out[[nm]]), " rows)")
  }
}
