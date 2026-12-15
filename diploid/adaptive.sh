#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
folder=$(realpath "$1")
export folder
{
    for mode in uniform weighted hierarchical random loss; do
        for seed in 11 12 13 14; do echo "$mode $seed"; done
    done
    for name in human rice sim; do
        for target in 0 3 5 7; do echo "$name $target"; done
    done
} | xargs -P 3 -n 2 bash -c 'uv run python experiment.py "$folder" "$@"' _
uv run python reduce_adaptive.py "$folder"
