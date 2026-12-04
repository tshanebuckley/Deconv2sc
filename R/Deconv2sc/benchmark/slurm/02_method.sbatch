#!/bin/bash
#SBATCH --job-name=bm-method
#SBATCH --output=slurm/logs/%x_%j.out
#SBATCH --error=slurm/logs/%x_%j.err
#SBATCH --time=03:00:00
#SBATCH --mem=64G
#SBATCH --cpus-per-task=4
# Defaults suit MuSiC. submit_all.sh overrides --time/--mem/--cpus-per-task per
# method on the sbatch command line, which takes precedence over these headers.
#
# Expects METHOD (and optionally RESOLUTIONS) in the environment:
#   sbatch --export=ALL,METHOD=BayesPrism slurm/02_method.sbatch

set -euo pipefail
cd "${BENCH_DIR:-$SLURM_SUBMIT_DIR}"
mkdir -p slurm/logs
[ -n "${R_MODULE:-}" ] && module load "$R_MODULE"

: "${METHOD:?set METHOD=MuSiC|Bisque|BayesPrism|COMPASS|CIBERSORTx}"
echo "method=$METHOD  cpus=${SLURM_CPUS_PER_TASK:-?}  mem=${SLURM_MEM_PER_NODE:-?}"

Rscript run_benchmark.R --stage method --methods "$METHOD" \
  ${RESOLUTIONS:+--resolutions "$RESOLUTIONS"} ${FORCE:-}
