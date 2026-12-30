#!/usr/bin/env bash
set -euo pipefail
study_root="${PAPER_STUDY_ROOT:?PAPER_STUDY_ROOT is required}"
repo_root="$(cd "$study_root/../.." && pwd)"
source "$repo_root/.venv/bin/activate"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MPLBACKEND=Agg
export MPLCONFIGDIR="${TMPDIR:-/tmp}/matplotlib-paper-j0"
python "$study_root/run_all.py" --root "$study_root" --workers 12
