# ---------------------------------------------------------------------------
# install.R -- dependencies.  Run once.
# ---------------------------------------------------------------------------
cran <- c("tidyverse", "yaml", "Matrix", "remotes", "BiocManager",
          "ggplot2", "scales", "Seurat", "cellGeometry")
new <- setdiff(cran, rownames(installed.packages()))
if (length(new)) install.packages(new, repos = "https://cloud.r-project.org")

bioc <- c("Biobase", "SingleCellExperiment", "SummarizedExperiment", "limma")
new <- setdiff(bioc, rownames(installed.packages()))
if (length(new)) BiocManager::install(new, ask = FALSE, update = FALSE)

# --- deconvolution methods -------------------------------------------------
if (!requireNamespace("MuSiC", quietly = TRUE))
  remotes::install_github("xuranw/MuSiC")

if (!requireNamespace("BisqueRNA", quietly = TRUE))
  install.packages("BisqueRNA", repos = "https://cloud.r-project.org")

if (!requireNamespace("BayesPrism", quietly = TRUE))
  remotes::install_github("Danko-Lab/BayesPrism/BayesPrism")

# CIBERSORTx has no R package: use https://cibersortx.stanford.edu or the
# licensed Docker image.  R/13_cibersortx.R writes its inputs and reads its
# outputs; see the README.

# cellGeometry is on CRAN (installed above with the other CRAN packages).
# COMPASS runs through the Deconv2sc functions in ../R -- nothing to fill in.

cat("\ninstalled:\n")
for (p in c("Seurat", "MuSiC", "BisqueRNA", "BayesPrism", "cellGeometry",
            "Biobase", "SingleCellExperiment", "tidyverse", "yaml"))
  cat(sprintf("  %-22s %s\n", p,
      if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else "MISSING"))
