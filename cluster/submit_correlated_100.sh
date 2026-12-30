#!/usr/bin/env bash
set -euo pipefail
repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
if [[ "$repo_root" != /scratch/* ]]; then
  echo "Sockeye requires submission from a checkout in /scratch" >&2
  exit 2
fi
cd "$repo_root"
if [[ ! -x "$repo_root/.venv/bin/python" ]]; then
  echo "Create $repo_root/.venv and install requirements.txt first" >&2
  exit 2
fi
export SCAN_CONFIG_DIR="${SCAN_CONFIG_DIR:-$repo_root/examples/correlated_100}"
export SCAN_OUTPUT="${SCAN_OUTPUT:-$repo_root/results/correlated_100_data}"
export SCAN_REPO_ROOT="$repo_root"
"$repo_root/.venv/bin/python" - "$SCAN_CONFIG_DIR" <<'PY'
import json
import sys
from pathlib import Path

folder = Path(sys.argv[1])
names = [f"{dimension}d_ell{ell}" for dimension in (1, 2) for ell in (0, 1, 2, 5)]
configs = [json.loads((folder / f"{name}.json").read_text()) for name in names]
reference = configs[0]
assert len(reference["alphas"]) == len(reference["sigmas"]) == 20
assert (reference["alphas"][0], reference["alphas"][-1]) == (0, 3)
assert (reference["sigmas"][0], reference["sigmas"][-1]) == (0, 20)
for config, dimension, ell in zip(configs, (1,) * 4 + (2,) * 4, (0, 1, 2, 5) * 2):
    assert (config["dimension"], config["size"], config["W"], config["gamma"], config["J"]) == (dimension, 500 if dimension == 1 else 50, 30, 10, 0)
    assert config["alphas"] == reference["alphas"] and config["sigmas"] == reference["sigmas"]
    assert config["models"] == [{"name": f"site_ell{ell}", "q": 1.0, "ell": ell}]
    assert config["sigma_u"] == 0.1 and config["seed"] == 28421
    assert config["realizations"] == 40 and config["starting_sites"] == "all"
    assert (config["time_log10_min"], config["time_log10_max"], config["time_count"]) == (6, 10, 240)
    assert config["checkpoint_every"] == 5
print("validated eight 20x20 correlated grids; 100 tasks x 4 points x 8 settings")
PY
mkdir -p "$SCAN_OUTPUT/slurm"
array_job="$(sbatch --parsable --account=st-rkrems-1 --partition=cascade \
  --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=2G --time=06:00:00 \
  --array=0-99 --job-name=correlated_100 \
  --output="$SCAN_OUTPUT/slurm/%A_%a.out" \
  "$repo_root/cluster/run_correlated_100_task.sh")"
collector_job="$(sbatch --parsable --account=st-rkrems-1 --partition=cascade \
  --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=2G --time=00:30:00 \
  --dependency="afterok:$array_job" --job-name=correlated_100_collect \
  --output="$SCAN_OUTPUT/slurm/collect_%j.out" \
  "$repo_root/cluster/collect_correlated_100.sh")"
echo "array_job=$array_job collector_job=$collector_job output=$SCAN_OUTPUT"
