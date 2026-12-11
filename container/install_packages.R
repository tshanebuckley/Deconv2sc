# ---------------------------------------------------------------------------
# install_packages.R -- the R packages the compass pipeline needs
#
# Used two ways:
#   container build   Rscript install_packages.R --scgate-db /opt/scgate_db
#   host R (no container, e.g. `module load r/4.6.0` on the cluster):
#     Rscript container/install_packages.R
#       installs into that R's own library (your user library when the site
#       library is read-only); execution.yml's r.lib stays null
#     Rscript container/install_packages.R --lib /path/to/r_lib
#       a separate library instead; then set r.lib to it
#
# Run it where there is internet. Fails if anything is missing at the end, and
# writes the installed versions to <library>/compass_R_packages.tsv
# (container: /opt/compass/R_packages.tsv). Refs for the GitHub packages can
# be pinned with --stacas-ref / --scgate-ref / --projectils-ref.
# ---------------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
arg <- function(flag, default = NULL) {
  i <- which(args == flag); if (!length(i) || i[1] == length(args)) default else args[i[1] + 1]
}
lib <- arg("--lib")
if (!is.null(lib)) {
  dir.create(lib, showWarnings = FALSE, recursive = TRUE)
  .libPaths(c(lib, .libPaths()))
}
target <- .libPaths()[1]
if (is.null(lib) && file.access(target, 2) != 0) {
  # site library is read-only (cluster module R): use R's own user library
  target <- path.expand(Sys.getenv("R_LIBS_USER"))
  dir.create(target, showWarnings = FALSE, recursive = TRUE)
  .libPaths(c(target, .libPaths()))
}
options(Ncpus = max(1L, parallel::detectCores() - 1L), timeout = 3600,
        repos = c(CRAN = "https://cloud.r-project.org"))
cat("installing into", target, "\n")

cran <- c("tidyverse", "yaml", "jsonlite", "Matrix", "remotes", "BiocManager",
          "ggplot2", "scales", "Seurat", "SeuratObject", "cellGeometry",
          "duckdb", "dbplyr", "glue", "rlang", "digest")
install.packages(setdiff(cran, rownames(installed.packages())), lib = target)

BiocManager::install(c("SingleCellExperiment", "SummarizedExperiment", "Biobase", "limma",
                       "DelayedArray", "HDF5Array", "CuratedAtlasQueryR", "UCell"),
                     ask = FALSE, update = FALSE, lib = target)

# Carmona lab: STACAS (integration), scGate (gating), ProjecTILs (projection)
gh <- function(repo, ref) remotes::install_github(paste0(repo, "@", ref), upgrade = "never", lib = target)
gh("carmonalab/STACAS",     arg("--stacas-ref", "master"))
gh("carmonalab/scGate",     arg("--scgate-ref", "master"))
gh("carmonalab/ProjecTILs", arg("--projectils-ref", "master"))

need <- c(cran, "SingleCellExperiment", "SummarizedExperiment", "Biobase",
          "CuratedAtlasQueryR", "STACAS", "scGate", "ProjecTILs")
missing <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("packages failed to install: ", paste(missing, collapse = ", "))

# scGate models: compute nodes often have no internet, so fetch them now
db <- arg("--scgate-db")
if (!is.null(db)) {
  dir.create(db, showWarnings = FALSE, recursive = TRUE)
  m <- scGate::get_scGateDB(destination = db)
  stopifnot(!is.null(m$human$generic$Tcell))
  cat("scGate models in", db, "-- set gate.scgate_db to this path\n")
}

ip <- installed.packages(lib.loc = .libPaths())[, c("Package", "Version", "LibPath")]
in_container <- is.null(lib) && file.access("/opt", 2) == 0   # root: the image build
vf <- if (in_container) "/opt/compass/R_packages.tsv" else file.path(target, "compass_R_packages.tsv")
dir.create(dirname(vf), showWarnings = FALSE, recursive = TRUE)
write.table(ip[order(ip[, "Package"]), ], vf, sep = "\t", quote = FALSE, row.names = FALSE)
cat("done; versions in", vf, "\n")
