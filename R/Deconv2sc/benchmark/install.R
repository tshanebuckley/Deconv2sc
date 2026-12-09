#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# install.R -- dependencies. Run once, on a node with internet access
# (usually the login node; BayesPrism and NMF compile C/C++, so give it a few
# minutes):
#
#   Rscript /path/to/benchmark/install.R [--config /path/to/config.yml]
#
# Reads the same config.yml as the benchmark:
#   project$r_lib        install target (null -> R's default library)
#   omnideconv$load      "source": clone omnideconv to omnideconv$src at
#                        omnideconv$ref; "package": install the package too
#
# Version pins that matter (see R/10_omnideconv.R):
#   MuSiC      omnideconv/MuSiC -- 0.3.0, the API omnideconv's wrapper calls.
#              Upstream MuSiC >= 1.0 will NOT work with it.
#   BayesPrism omnideconv/BayesPrism, which needs NMF >= 0.30.4.900 from
#              renozao/NMF@devel (CRAN's NMF 0.21 fails BayesPrism's install).
# ---------------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
a <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", a[startsWith(a, "--file=")])[1]))
i <- which(args == "--config")
config <- if (length(i)) args[i + 1] else file.path(here, "config.yml")

if (!requireNamespace("yaml", quietly = TRUE))
  install.packages("yaml", repos = "https://cloud.r-project.org")
source(file.path(here, "R", "00_config.R"))     # load_config(): the same path rules
cfg <- load_config(config, code_dir = here)
lib <- cfg$project$r_lib %||% .libPaths()[1]
say("installing into ", lib)
repos <- c(CRAN = "https://cloud.r-project.org")
has <- function(p) requireNamespace(p, quietly = TRUE)

cran <- c("tidyverse", "yaml", "Matrix", "remotes", "BiocManager", "scales",
          "Seurat", "cellGeometry", "parallelly",
          # MuSiC / Bisque / BayesPrism / NMF dependencies
          "nnls", "plyr", "MCMCpack", "limSolve", "snowfall", "pkgmaker",
          "gplots", "dendextend", "viridis", "stringr", "digest", "knitr",
          # sourced by COMPASS from ../R (markers.R, utils.R)
          "circlize", "arrow", "uwot", "dbscan", "ggrepel", "ggforce")
new <- cran[!vapply(cran, has, logical(1))]
if (length(new)) install.packages(new, lib = lib, repos = repos)

bioc <- c("Biobase", "SingleCellExperiment", "SummarizedExperiment",
          "scran", "BiocParallel", "ComplexHeatmap")
new <- bioc[!vapply(bioc, has, logical(1))]
if (length(new)) BiocManager::install(new, lib = lib, ask = FALSE, update = FALSE)

gh <- function(repo, pkg, min = NULL) {
  ok <- has(pkg) && (is.null(min) || utils::packageVersion(pkg) >= min)
  if (!ok) remotes::install_github(repo, lib = lib, upgrade = "never",
                                   dependencies = FALSE, force = TRUE)
}
gh("renozao/NMF@devel",     "NMF", min = "0.30.4.900")   # before BayesPrism
gh("omnideconv/MuSiC",      "MuSiC")
gh("cozygene/bisque",       "BisqueRNA")
gh("omnideconv/BayesPrism", "BayesPrism")
if (has("MuSiC") && utils::packageVersion("MuSiC") >= "1.0.0")
  warning("MuSiC ", utils::packageVersion("MuSiC"), " is upstream MuSiC, not the ",
          "omnideconv fork (0.3.0); omnideconv's wrapper needs the fork. Remove it ",
          "and rerun: remove.packages('MuSiC')")

# --- omnideconv itself -----------------------------------------------------
if (identical(cfg$omnideconv$load %||% "source", "source")) {
  src <- cfg$omnideconv$src
  ref <- cfg$omnideconv$ref
  if (!dir.exists(file.path(src, ".git"))) {
    say("cloning omnideconv into ", src)
    dir.create(dirname(src), showWarnings = FALSE, recursive = TRUE)
    st <- system2("git", c("clone", "https://github.com/omnideconv/omnideconv.git", shQuote(src)))
    if (st != 0) stop("git clone failed")
  }
  if (!is.null(ref)) {
    system2("git", c("-C", shQuote(src), "fetch", "--quiet", "origin"))
    st <- system2("git", c("-C", shQuote(src), "checkout", "--quiet", ref))
    if (st != 0) stop("could not check out omnideconv ref ", ref)
  }
} else {
  # Note: loading the package runs its .onLoad, which installs Miniconda and an
  # r-omnideconv conda env the first time. Doing it here, on a node with
  # internet, keeps that out of the batch jobs.
  gh("omnideconv/omnideconv", "omnideconv")
  suppressMessages(requireNamespace("omnideconv"))
}

cat("\ninstalled:\n")
for (p in c("Seurat", "cellGeometry", "MuSiC", "BisqueRNA", "BayesPrism", "NMF",
            "Biobase", "SingleCellExperiment", "tidyverse", "yaml",
            if (identical(cfg$omnideconv$load, "package")) "omnideconv"))
  cat(sprintf("  %-22s %s\n", p,
      if (has(p)) as.character(utils::packageVersion(p)) else "MISSING"))
if (identical(cfg$omnideconv$load %||% "source", "source")) {
  commit <- system2("git", c("-C", shQuote(cfg$omnideconv$src), "rev-parse", "--short", "HEAD"),
                    stdout = TRUE)
  cat(sprintf("  %-22s source %s @ %s\n", "omnideconv", cfg$omnideconv$src, commit))
}
