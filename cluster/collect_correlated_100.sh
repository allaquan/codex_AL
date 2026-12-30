#!/usr/bin/env bash
set -euo pipefail
repo_root="${SCAN_REPO_ROOT:-${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}}"
source "$repo_root/.venv/bin/activate"
export MPLBACKEND=Agg
export MPLCONFIGDIR="${TMPDIR:-/tmp}/matplotlib-correlated-100"
config_dir="${SCAN_CONFIG_DIR:-$repo_root/examples/correlated_100}"
output="${SCAN_OUTPUT:-$repo_root/results/correlated_100_data}"
for name in 1d_ell0 1d_ell1 1d_ell2 1d_ell5 2d_ell0 2d_ell1 2d_ell2 2d_ell5; do
  config="$config_dir/$name.json"
  result="$(python "$repo_root/cluster/scan.py" collect "$config" --output "$output")"
  python "$repo_root/cluster/plot.py" "$result" --output="${result%.npz}.png"
done
