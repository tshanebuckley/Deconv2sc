# ---------------------------------------------------------------------------
# _figures.R -- shared start of every benchmark figure script
#
#   Rscript scripts/figures/benchmark<N>_<name>.R --test-dir <dir> [--out dir] [--format svg|png] [--lib path]
#
# --test-dir  a test's published folder (the one holding scores.csv, test.json)
# --out       where the figures go (default: --test-dir)
# --format    svg (default; resizable) or png (a quick look)
# --lib       an extra R library put first on .libPaths()
# No params.json and no bundle: a figure reads only the published tables.
# ---------------------------------------------------------------------------
.args <- commandArgs(trailingOnly = TRUE)
getarg <- function(flag, default = NULL) {
  i <- which(.args == flag)
  if (!length(i) || i[1] == length(.args)) return(default)
  .args[i[1] + 1]
}
.lib <- getarg("--lib")
if (!is.null(.lib)) .libPaths(c(.lib, .libPaths()))
.this_script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
LIB_DIR <- normalizePath(file.path(dirname(.this_script), "..", "..", "lib"))
source(file.path(LIB_DIR, "00_utils.R"))
source(file.path(LIB_DIR, "50_figures.R"))
suppressPackageStartupMessages(library(ggplot2))

TEST_DIR <- getarg("--test-dir")
if (is.null(TEST_DIR) || !dir.exists(TEST_DIR)) stop("figures: --test-dir must name a test's results folder")
OUT_DIR <- getarg("--out", TEST_DIR)
FORMAT <- getarg("--format", "svg")
if (!FORMAT %in% c("svg", "png")) stop("figures: --format must be svg or png")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
TEST <- fig_test(TEST_DIR)
