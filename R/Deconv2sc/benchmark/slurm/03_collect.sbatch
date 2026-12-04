#!/bin/bash
#SBATCH --job-name=bm-collect
#SBATCH --output=slurm/logs/collect_%j.out
#SBATCH --error=slurm/logs/collect_%j.err
#SBATCH --time=00:20:00
#SBATCH --mem=8G
#SBATCH --cpus-per-task=1
# Reads results/fits/*.rds, scores, writes the tables and figures.
# Safe to rerun at any time -- it never touches a fit.

set -euo pipefail
cd "${BENCH_DIR:-$SLURM_SUBMIT_DIR}"
mkdir -p slurm/logs
[ -n "${R_MODULE:-}" ] && module load "$R_MODULE"

Rscript run_benchmark.R --stage collect
