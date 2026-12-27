#!/usr/bin/env bash
# Provide a fresh output path. All code generation and compilation are temporary.
set -euo pipefail
if [[ $# -ne 1 ]]; then
    echo "Usage: bash reproduce.sh NEW_OUTPUT_DIRECTORY" >&2
    exit 2
fi
mkdir -- "$1"
out=$(cd -- "$1" && pwd)
cd -- "$(dirname -- "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
j=${JOBS:-4}
bin=$(mktemp -d)
trap 'rm -f -- "$bin"/{original,measure,vector,athermal,diagnostic}; rmdir -- "$bin"' EXIT
for profile in original measure vector athermal diagnostic; do
    python3 build.py "$bin/$profile" "$profile"
done
python3 check.py --bin "$bin" | tee "$out/verification.txt"
python3 limits.py | tee "$out/limits.txt"
python3 run.py "$bin/measure" "$out/runs" D2 D3 D4 D5 D6 F4 F6 F4half F6half -j "$j"
python3 run.py "$bin/measure" "$out/runs" H4 --last 1 -j 1
python3 run.py "$bin/vector" "$out/runs" H4 --first 1 -j "$j"
python3 run.py "$bin/vector" "$out/runs" H6 -j "$j"
python3 run.py "$bin/athermal" "$out/runs" N -j "$j"
python3 sampling.py "$bin/diagnostic" "$out" | tee "$out/sampling.log"
python3 analyse.py "$out" --full
python3 plot.py "$out"
