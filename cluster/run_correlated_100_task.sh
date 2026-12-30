#!/usr/bin/env bash
set -euo pipefail
repo_root="${SCAN_REPO_ROOT:-${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}}"
source "$repo_root/.venv/bin/activate"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
config_dir="${SCAN_CONFIG_DIR:-$repo_root/examples/correlated_100}"
output="${SCAN_OUTPUT:-$repo_root/results/correlated_100_data}"
array_index="${SLURM_ARRAY_TASK_ID:?SLURM_ARRAY_TASK_ID is required}"
if (( array_index < 0 || array_index > 99 )); then
  echo "Array index must be 0..99" >&2
  exit 2
fi
for name in 1d_ell0 1d_ell1 1d_ell2 1d_ell5 2d_ell0 2d_ell1 2d_ell2 2d_ell5; do
  for offset in 0 1 2 3; do
    point=$((4 * array_index + offset))
    echo "$(date -Is) array=$array_index point=$point starting=$name"
    python "$repo_root/cluster/scan.py" run-task "$config_dir/$name.json" --index "$point" --output "$output"
    echo "$(date -Is) array=$array_index point=$point finished=$name"
  done
done
