#!/bin/bash
#SBATCH --job-name=bm-prepare
#SBATCH --output=slurm/logs/prepare_%j.out
#SBATCH --error=slurm/logs/prepare_%j.err
#SBATCH --time=04:00:00
#SBATCH --mem=96G
#SBATCH --cpus-per-task=4
# Peak memory is both Seurat atlases plus the merged copy resident together.
# Drops to a few GB if every enabled method uses markers_source=simulation,
# in which case no Seurat object is loaded at all.

# set -euo pipefail
# cd "${BENCH_DIR:-$SLURM_SUBMIT_DIR}"
# mkdir -p slurm/logs
# [ -n "${R_MODULE:-}" ] && module load "$R_MODULE"
# ${FORCE:-}

cd ..
module load r/4.6.0

Rscript run_benchmark.R --stage prepare 
