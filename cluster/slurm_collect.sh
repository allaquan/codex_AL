#!/usr/bin/env bash
set -euo pipefail
repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$repo_root/.venv/bin/activate"
python "$repo_root/cluster/scan.py" collect "$SCAN_CONFIG" --output "$SCAN_OUTPUT"
