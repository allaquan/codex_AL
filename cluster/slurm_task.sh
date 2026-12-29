#!/usr/bin/env bash
set -euo pipefail
repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$repo_root/.venv/bin/activate"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python "$repo_root/cluster/scan.py" run-task "$SCAN_CONFIG" --output "$SCAN_OUTPUT" --index "$SLURM_ARRAY_TASK_ID"
