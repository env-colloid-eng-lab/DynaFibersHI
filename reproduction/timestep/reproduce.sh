#!/usr/bin/env bash
# bash reproduce.sh NEW_OUTPUT_ROOT [PREVIOUS_CUNHA2026_DIRECTORY]
set -euo pipefail
if [[ $# -lt 1 || $# -gt 2 ]]; then
    echo "Usage: bash reproduce.sh NEW_OUTPUT_ROOT [PREVIOUS_CUNHA2026_DIRECTORY]" >&2
    exit 2
fi
previous=()
if [[ $# == 2 ]]; then
    previous=(--baseline "$(cd -- "$2" && pwd)")
fi
mkdir -- "$1"
out=$(cd -- "$1" && pwd)
cd -- "$(dirname -- "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
bin=$(mktemp -d)
trap 'rm -f -- "$bin/observe"; rmdir -- "$bin"' EXIT
python3 compile.py "$bin/observe"
python3 test_observer.py | tee "$out/regression.txt"
python3 test_analysis.py | tee -a "$out/regression.txt"
python3 simulate.py "$bin/observe" "$out" "${previous[@]}" -j "${JOBS:-5}" | tee "$out/batch.log"
python3 convergence.py "$out" "${previous[@]}" | tee "$out/checks.txt"
python3 charts.py "$out"
