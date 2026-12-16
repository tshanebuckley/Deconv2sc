#!/usr/bin/env Rscript
# tools/lint.R -- lint the repository's R code with the settings in .lintr
#   Rscript tools/lint.R          report; exit 1 if anything is found
#   Rscript tools/lint.R --fix    restyle with styler (tidyverse) first
dirs <- c("src/compass/pipeline", "R/Deconv2sc/R", "tests")
if ("--fix" %in% commandArgs(trailingOnly = TRUE)) {
  for (d in dirs) styler::style_dir(d, recursive = TRUE, style = styler::tidyverse_style, scope = "tokens")
}
found <- unlist(lapply(dirs, lintr::lint_dir), recursive = FALSE)
class(found) <- "lints"
if (length(found)) {
  print(found)
  message(length(found), " lint finding(s)")
  quit(status = 1)
}
message("lintr: no findings")
