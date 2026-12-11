#!/bin/bash -l
#SBATCH --job-name=compass-setup
#SBATCH --account=hpark
#SBATCH --partition=smp
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=128G
#SBATCH --time=12:00:00
#SBATCH --output=compass-setup_%j.out
#SBATCH --mail-user=tsb31@pitt.edu
#SBATCH --mail-type=END,FAIL
# ---------------------------------------------------------------------------
# One-time setup + atlas merge for the compass benchmark
#
#   sbatch R/Deconv2sc/benchmark/compass/slurm/setup_and_merge.sbatch
#
# Submit from the repository root: Slurm starts the job in the directory it
# was submitted from, and every path below is relative to that root.
#
#   1. install the R packages into the module R's own library (your user
#      library); skipped when they all load already. execution.yml keeps
#      r.lib: null, so the pipeline's tasks use the same library
#   2. fetch the scGate models into compass/data/scgate_db
#   3. merge the TCM CD4 + CD8 atlases, inside THIS job (--profile local),
#      so nothing is left running anywhere afterwards
#
# Needs internet on the node (CRAN/Bioconductor/GitHub). Re-submit after a
# failure: finished steps are skipped, updated or cached.
# ---------------------------------------------------------------------------
set -euo pipefail

if [ ! -f pyproject.toml ] || [ ! -d src/compass ]; then
  echo "error: submit this from the repository root (found $(pwd))" >&2
  exit 1
fi
echo "== $(date)  host $(hostname)  in $(pwd)"

# --- 1. R packages ---------------------------------------------------------
echo "== step 1: R packages"
module load r/4.6.0
if Rscript -e 'p <- c("Seurat", "cellGeometry", "CuratedAtlasQueryR", "STACAS", "scGate", "ProjecTILs");
               quit(status = as.integer(!all(vapply(p, requireNamespace, logical(1), quietly = TRUE))))'; then
  echo "R packages already installed"
else
  Rscript container/install_packages.R
fi
Rscript -e 'cat("R library:", .libPaths()[1], "\n")'

# --- 2. scGate models ------------------------------------------------------
echo "== step 2: scGate models"
bash R/Deconv2sc/benchmark/compass/scripts/fetch_scgate_models.sh

# --- 3. merge the atlas ----------------------------------------------------
echo "== step 3: merge atlas (runs inside this job)"
pixi run compass merge-atlas R/Deconv2sc/benchmark/compass/atlas/tcm.yml --profile local
echo "== metadata summary (check CancerType / TissueType for contexts/skcm.yml):"
head -n 40 R/Deconv2sc/benchmark/compass/atlas_build/tcm/metadata_summary.tsv
echo "== done $(date)"
