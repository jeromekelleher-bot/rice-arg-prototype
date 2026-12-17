#!/bin/bash
# Keep the release logs local. The report extracts only compact comparisons.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
src=${TSLS:-$PWD/../../tskit-dev/tsls}
base=${BASELINE:-$PWD/../../tskit-dev/tsls-base48}
run_window() {
    local build=$1 name=$2
    shift 2
    PYTHONPATH="$build:$PWD/scripts:$PWD/diploid" uv run --no-project work/a2/bin/python scripts/dip48.py "$@" >>"work/dip48/$name.log"
}
for p in pilot distal; do
    run_window "$base" base "$p" 2000 --models conserving
    run_window "$base" base2 "$p" 2000 --models all_nodes tree_nodes
    run_window "$base" base "$p" 10000 --models conserving
    run_window "$src" final "$p" 2000 --repeat 3 --models conserving
    run_window "$src" final "$p" 2000 --models all_nodes tree_nodes
    run_window "$src" final "$p" 10000 --models conserving --targets 3 5 0 1 2 4 6 7
    run_window "$src" final "$p" 100000 --models conserving
done
