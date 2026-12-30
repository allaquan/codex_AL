#!/usr/bin/env bash
set -euo pipefail
repo_root="${SCAN_REPO_ROOT:-${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}}"
source "$repo_root/.venv/bin/activate"
export MPLBACKEND=Agg
config_dir="${SCAN_CONFIG_DIR:-$repo_root/examples/uncorrelated_400}"
output="${SCAN_OUTPUT:-$repo_root/results/uncorrelated_400_data}"
for name in 1d_W30_g10 1d_W30_g30 1d_W10_g30 2d_W30_g10 2d_W30_g30 2d_W10_g30; do
  config="$config_dir/$name.json"
  result="$(python "$repo_root/cluster/scan.py" collect "$config" --output "$output")"
  python "$repo_root/cluster/plot.py" "$result" --output="${result%.npz}.png"
done
