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
export SCAN_CONFIG_DIR="${SCAN_CONFIG_DIR:-$repo_root/examples/uncorrelated_400}"
export SCAN_OUTPUT="${SCAN_OUTPUT:-$repo_root/results/uncorrelated_400_data}"
export SCAN_REPO_ROOT="$repo_root"
"$repo_root/.venv/bin/python" "$repo_root/cluster/scan.py" plan "$SCAN_CONFIG_DIR/1d_W30_g10.json" --output "$SCAN_OUTPUT"
"$repo_root/.venv/bin/python" - "$SCAN_CONFIG_DIR" <<'PY'
import json
import sys
from pathlib import Path

folder = Path(sys.argv[1])
names = ("1d_W30_g10", "1d_W30_g30", "1d_W10_g30",
         "2d_W30_g10", "2d_W30_g30", "2d_W10_g30")
configs = [json.loads((folder / f"{name}.json").read_text()) for name in names]
reference = configs[0]
assert len(reference["alphas"]) == len(reference["sigmas"]) == 20
assert reference["alphas"][0] == reference["sigmas"][0] == 0
assert reference["alphas"][-1] == 3 and reference["sigmas"][-1] == 20
for config, (dimension, size, W, gamma) in zip(configs,
        ((1, 500, 30, 10), (1, 500, 30, 30), (1, 500, 10, 30),
         (2, 50, 30, 10), (2, 50, 30, 30), (2, 50, 10, 30))):
    assert (config["dimension"], config["size"], config["W"], config["gamma"]) == (dimension, size, W, gamma)
    assert config["alphas"] == reference["alphas"] and config["sigmas"] == reference["sigmas"]
    assert config["models"] == [{"name": "iid", "q": 0.0, "ell": 0.0}]
    assert config["time_log10_min"] == 6 and config["time_log10_max"] == 10
    assert config["realizations"] == 40 and config["starting_sites"] == "all"
print("validated six 20x20 uncorrelated grids")
PY
mkdir -p "$SCAN_OUTPUT/slurm"
array_job="$(sbatch --parsable --account=st-rkrems-1 --partition=cascade \
  --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=2G --time=06:00:00 \
  --array=0-399 --job-name=uncorrelated_400 \
  --output="$SCAN_OUTPUT/slurm/%A_%a.out" \
  "$repo_root/cluster/run_uncorrelated_400_task.sh")"
collector_job="$(sbatch --parsable --account=st-rkrems-1 --partition=cascade \
  --nodes=1 --ntasks=1 --cpus-per-task=1 --mem=2G --time=00:30:00 \
  --dependency="afterok:$array_job" --job-name=uncorrelated_400_collect \
  --output="$SCAN_OUTPUT/slurm/collect_%j.out" \
  "$repo_root/cluster/collect_uncorrelated_400.sh")"
echo "array_job=$array_job collector_job=$collector_job output=$SCAN_OUTPUT"
