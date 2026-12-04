#!/bin/bash
# ---------------------------------------------------------------------------
# submit_all.sh -- chain prepare -> methods -> collect with Slurm dependencies.
#
#   bash slurm/submit_all.sh                  every enabled method
#   bash slurm/submit_all.sh BayesPrism       one method, then collect
#   FORCE=--force bash slurm/submit_all.sh    ignore the fit cache
#
# Methods run concurrently and independently; collect waits for all of them via
# afterany, so a single failure still produces a report for the rest.
# ---------------------------------------------------------------------------
set -euo pipefail

BENCH_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$BENCH_DIR"
mkdir -p slurm/logs

# pulled from config.yml so there is one place to set them
ACCOUNT=$(  grep -E '^\s*account:'   config.yml | head -1 | sed 's/.*: *//; s/"//g')
PARTITION=$(grep -E '^\s*partition:' config.yml | head -1 | sed 's/.*: *//; s/"//g')
R_MODULE=$( grep -E '^\s*r_module:'  config.yml | head -1 | sed 's/.*: *//; s/"//g')
[ "$ACCOUNT"   = "null" ] && ACCOUNT=""
[ "$PARTITION" = "null" ] && PARTITION=""
[ "$R_MODULE"  = "null" ] && R_MODULE=""

COMMON=""
[ -n "$ACCOUNT" ]   && COMMON="$COMMON -A $ACCOUNT"
[ -n "$PARTITION" ] && COMMON="$COMMON -p $PARTITION"
EXPORTS="ALL,BENCH_DIR=$BENCH_DIR,R_MODULE=$R_MODULE,FORCE=${FORCE:-}"

# Methods: explicit arguments win, otherwise whatever config.yml has enabled.
# R parses its own YAML so there is one source of truth and no grep here.
if [ $# -gt 0 ]; then
  METHODS=("$@")
else
  mapfile -t METHODS < <(Rscript run_benchmark.R --list-methods)
fi
# CIBERSORTx runs in a browser, not on the cluster; its input files are written
# by whichever method job runs, so it gets no sbatch job of its own.
FILTERED=()
for M in "${METHODS[@]}"; do
  [ -z "$M" ] && continue
  if [ "$M" = "CIBERSORTx" ]; then
    echo "note: CIBERSORTx is enabled but gets no Slurm job (web app); its"
    echo "      input files are written during the method stage."
    continue
  fi
  FILTERED+=("$M")
done
METHODS=("${FILTERED[@]}")
if [ ${#METHODS[@]} -eq 0 ]; then
  echo "No methods to submit. Enable some in config.yml or pass them as arguments." >&2
  exit 1
fi
echo "methods: ${METHODS[*]}"

# per-method resources; see slurm/README.md for the basis
res_for () {
  case "$1" in
    MuSiC)      echo "--time=03:00:00 --mem=64G --cpus-per-task=4" ;;
    Bisque)     echo "--time=02:00:00 --mem=48G --cpus-per-task=2" ;;
    BayesPrism) echo "--time=12:00:00 --mem=96G --cpus-per-task=8" ;;
    COMPASS)    echo "--time=00:30:00 --mem=16G --cpus-per-task=2" ;;
    *)          echo "--time=02:00:00 --mem=32G --cpus-per-task=2" ;;
  esac
}

PREP=$(sbatch $COMMON --export="$EXPORTS" --parsable slurm/01_prepare.sbatch)
echo "prepare      -> $PREP"

DEPS=""
for M in "${METHODS[@]}"; do
  JID=$(sbatch $COMMON $(res_for "$M") \
        --job-name="bm-$M" --dependency=afterok:"$PREP" \
        --export="$EXPORTS,METHOD=$M" --parsable slurm/02_method.sbatch)
  echo "$(printf '%-12s' "$M") -> $JID   $(res_for "$M")"
  DEPS="${DEPS:+$DEPS:}$JID"
done

COLLECT=$(sbatch $COMMON --dependency=afterany:"$DEPS" \
          --export="$EXPORTS" --parsable slurm/03_collect.sbatch)
echo "collect      -> $COLLECT  (afterany:$DEPS)"
echo
echo "watch:  squeue -u \$USER ; tail -f slurm/logs/*.out"
