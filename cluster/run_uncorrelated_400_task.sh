#!/usr/bin/env bash
set -euo pipefail
repo_root="${SCAN_REPO_ROOT:-${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}}"
source "$repo_root/.venv/bin/activate"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
config_dir="${SCAN_CONFIG_DIR:-$repo_root/examples/uncorrelated_400}"
output="${SCAN_OUTPUT:-$repo_root/results/uncorrelated_400_data}"
index="${SLURM_ARRAY_TASK_ID:?SLURM_ARRAY_TASK_ID is required}"
for name in 1d_W30_g10 1d_W30_g30 1d_W10_g30 2d_W30_g10 2d_W30_g30 2d_W10_g30; do
  echo "$(date -Is) index=$index starting=$name"
  python "$repo_root/cluster/scan.py" run-task "$config_dir/$name.json" --index "$index" --output "$output"
  echo "$(date -Is) index=$index finished=$name"
done
