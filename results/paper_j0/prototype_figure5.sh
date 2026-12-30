#!/usr/bin/env bash
set -euo pipefail
study_root="${PAPER_STUDY_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
if [[ ! -f "$study_root/compute.py" && -n "${SLURM_SUBMIT_DIR:-}" ]]; then
  study_root="$SLURM_SUBMIT_DIR/results/paper_j0"
fi
repo_root="$(cd "$study_root/../.." && pwd)"
"$repo_root/.venv/bin/python" "$study_root/compute.py" --dimension 2 --size 80 --model isotropic --rep 0
"$repo_root/.venv/bin/python" "$study_root/compute.py" --dimension 2 --size 80 --model random --rep 0
"$repo_root/.venv/bin/python" "$study_root/make_figures.py" --figure 5
