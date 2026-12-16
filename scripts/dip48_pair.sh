#!/bin/bash
# Paired release builds. The first call warms each new process.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
src=${TSLS:-$PWD/../../tskit-dev/tsls}
base=${BASELINE:-$PWD/../../tskit-dev/tsls-base48}
for panel in pilot distal; do
    for build in "$base" "$src" "$src" "$base" "$base" "$src"; do
        PYTHONPATH="$build:$PWD/scripts:$PWD/diploid" uv run --no-project work/a2/bin/python scripts/dip48.py "$panel" 2000 --targets 3 --ranks 4 --models conserving --repeat 2
    done
done
