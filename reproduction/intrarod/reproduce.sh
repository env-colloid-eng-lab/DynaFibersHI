#!/usr/bin/env bash
# Generate fresh runs and verify the requested rows of results/summary.csv.
set -euo pipefail
mode=--all
if (( $# >= 2 )); then mode=$2; fi
if (( $# < 1 || $# > 2 )) || [[ "$mode" != --all && "$mode" != --intra-only ]]; then
    echo "Usage: bash reproduce.sh NEW_DIRECTORY [--intra-only|--all]" >&2
    exit 2
fi
out=$(realpath -m "${1:?supply a new output directory}")
mkdir "$out"
mkdir "$out/runs"
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python3 ../panels/compile_panels.py "$out/paired" --fast
if [[ "$mode" == --all ]]; then
    python3 ../panels/compile_panels.py "$out/stock"
    grep '^H120p6 ' ../panels/main.plan > "$out/hi.plan"
    grep '^F120p6 ' ../panels/fd.plan > "$out/fd.plan"
    python3 ../panels/jobs.py "$out/paired" "$out/runs" "$out/hi.plan"
    python3 ../panels/jobs.py "$out/stock" "$out/runs" "$out/fd.plan"
fi
python3 ../panels/jobs.py "$out/paired" "$out/runs" intra.plan
python3 compare.py "$out/runs" "$mode" --check > "$out/summary.csv"
