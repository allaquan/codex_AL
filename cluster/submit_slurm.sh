#!/usr/bin/env bash
set -euo pipefail
if [[ $# -lt 1 || $# -gt 2 ]]; then
  echo "usage: bash cluster/submit_slurm.sh CONFIG.json [OUTPUT_DIR]" >&2
  exit 2
fi
repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
if [[ ! -f "$repo_root/.venv/bin/activate" ]]; then
  echo "Create .venv and install requirements.txt first" >&2
  exit 2
fi
config="$(python3 -c 'from pathlib import Path; import sys; print(Path(sys.argv[1]).resolve())' "$1")"
output="$(python3 -c 'from pathlib import Path; import sys; print(Path(sys.argv[1]).resolve())' "${2:-$repo_root/results}")"
read -r points digest < <(python3 - "$config" <<'PY'
import hashlib, json, sys
config = json.load(open(sys.argv[1]))
canonical = json.dumps(config, sort_keys=True, separators=(',', ':'))
print(len(config['alphas']) * len(config['sigmas']), hashlib.sha256(canonical.encode()).hexdigest()[:16])
PY
)
mkdir -p "$output/$digest/slurm"
export SCAN_CONFIG="$config" SCAN_OUTPUT="$output"
job_id="$(sbatch --parsable --array="0-$((points-1))%${SCAN_CONCURRENCY:-32}" \
  --cpus-per-task=1 --mem="${SCAN_MEMORY:-8G}" --time="${SCAN_TIME:-24:00:00}" \
  --output="$output/$digest/slurm/%A_%a.out" \
  "$repo_root/cluster/slurm_task.sh")"
collector_id="$(sbatch --parsable --dependency="afterok:$job_id" \
  --cpus-per-task=1 --mem=2G --time=00:30:00 \
  --output="$output/$digest/slurm/collect_%j.out" \
  "$repo_root/cluster/slurm_collect.sh")"
echo "array_job=$job_id collector_job=$collector_id points=$points results=$output/$digest"
