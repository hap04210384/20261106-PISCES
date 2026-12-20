#!/usr/bin/env bash
# Quick CPU benchmark. Usage: bash benchmark/run_benchmark.sh [exe-dir]
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
command -v python3 >/dev/null || { echo "ERROR: python3 not found on PATH"; exit 1; }
python3 "$here/run_benchmark.py" "$@"
