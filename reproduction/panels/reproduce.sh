#!/usr/bin/env bash
set -euo pipefail
# Use a fresh output directory. OMP and BLAS are single-threaded within each job.
out=$(realpath -m "${1:?specify a new output directory}")
jobs=${2:-4}
previous=()
if [[ $# -ge 3 ]]; then
    previous=(--baseline "$(realpath "$3")")
    test -f "$3/replicas.csv" && test -d "$3/runs" || { echo "Missing baseline results in $3" >&2; exit 2; }
fi
mkdir -- "$out"
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
mkdir "$out/bin"
python3 check_panels.py
python3 compile_panels.py "$out/bin/stock"
python3 compile_panels.py "$out/bin/paired" --fast
python3 compile_panels.py "$out/bin/verify_all" --verify
python3 jobs.py "$out/bin/verify_all" "$out/verification" verify.plan -j 1
for f in "$out"/verification/*/run.log; do
    basename "$(dirname "$f")"
    grep maxerrors "$f" | tail -1
done | tee "$out/kernel_all.txt"
# The same .plan files can be submitted independently to separate workers.
for plan in large main sweep dilute replay fd statistics fd_more; do
    case $plan in
        dilute|replay|fd|fd_more|statistics) exe=stock ;;
        *) exe=paired ;;
    esac
    python3 jobs.py "$out/bin/$exe" "$out/runs" "$plan.plan" -j "$jobs" | tee "$out/$plan.log"
done
python3 analyse_panels.py "$out" "$out/results" "${previous[@]}"
python3 check_panels.py "$out/results"
python3 draw_panels.py "$out/results"
