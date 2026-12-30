#!/usr/bin/env bash
set -euo pipefail
study_root="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo_root="$(cd "$study_root/../.." && pwd)"
if [[ "$repo_root" != /scratch/* ]]; then
  echo "Submit from a /scratch checkout" >&2
  exit 2
fi
if [[ ! -x "$repo_root/.venv/bin/python" ]]; then
  echo "Missing $repo_root/.venv; create it and install requirements.txt" >&2
  exit 2
fi
mkdir -p "$study_root/slurm"
export PAPER_STUDY_ROOT="$study_root"
job="$(sbatch --parsable --account=st-rkrems-1 --partition=cascade \
  --nodes=1 --ntasks=1 --cpus-per-task=12 --mem=48G --time=06:00:00 \
  --job-name=paper_j0 --output="$study_root/slurm/%j.out" \
  "$study_root/slurm_job.sh")"
echo "job=$job output=$study_root"
