#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# fetch_scgate_models.sh -- the scGate gating models, for nodes without internet
#
#   bash R/Deconv2sc/benchmark/compass/scripts/fetch_scgate_models.sh [dest] [ref]
#
#   dest  where the models go (default: ../data/scgate_db, i.e. the path
#         steps/label_transfer.yml's gate.scgate_db already points at)
#   ref   a scGate_models branch, tag or commit to pin (default: master)
#
# Lays the models out as <dest>/scGate_models-master/, the folder
# scGate::get_scGateDB(destination = <dest>) looks for, so the pipeline reads
# them without downloading. Uses git, not R, so it works on any login node.
# Re-running updates an existing copy to `ref`.
# ---------------------------------------------------------------------------
set -euo pipefail

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
dest="${1:-$here/../data/scgate_db}"
ref="${2:-master}"
repo="https://github.com/carmonalab/scGate_models.git"
target="$dest/scGate_models-master"      # the name get_scGateDB() expects for version "latest"

mkdir -p "$dest"
if [ -d "$target/.git" ]; then
  echo "updating $target -> $ref"
  git -C "$target" fetch --quiet --depth 1 origin "$ref"
  git -C "$target" checkout --quiet FETCH_HEAD
else
  echo "cloning $repo ($ref) -> $target"
  git clone --quiet "$repo" "$target"
  git -C "$target" checkout --quiet "$ref"
fi

test -d "$target/human/generic" || { echo "error: $target/human/generic missing" >&2; exit 1; }
echo "scGate models at $target (commit $(git -C "$target" rev-parse --short HEAD))"
echo "gate.scgate_db should point at: $(cd "$dest" && pwd)"
