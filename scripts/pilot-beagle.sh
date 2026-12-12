#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
base=$(realpath ../rice-data/run/dev)
out="$base/tuning/beagle"
mkdir -p "$out" work
exec 9>"$out/lock"
flock -n 9 || exit 0
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for tool in beagle bref3; do
    if [[ ! -s work/$tool.jar ]]; then
        curl -fLsS "https://faculty.washington.edu/browning/beagle/$tool.27Feb25.75f.jar" -o "work/$tool.jar"
    fi
done
runner=(uv run --no-project --python work/a2/bin/python python)
"${runner[@]}" scripts/beagle_panel.py "$base"
"${runner[@]}" scripts/beagle_trials.py "$base" --workers 6
