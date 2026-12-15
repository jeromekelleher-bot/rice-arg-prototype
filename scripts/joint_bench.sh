#!/bin/bash
# Compare extension builds with identical inputs in separate processes.
set -euo pipefail
export UV_PYTHON=${UV_PYTHON:-$PWD/work/a2/bin/python}
export OPENBLAS_NUM_THREADS=1
old=${TSLS_BEFORE:-$PWD/work/joint/before}
new=${TSLS_JOINT:-$PWD/../../tskit-dev/tsls-joint}
report=work/joint/batch-repeat.csv
echo panel,sites,rank,mode,batch_cpu_s,max_diff > "$report"
for mode in before single after single after before after before single; do
    src=$new
    if [[ $mode == before ]]; then
        src=$old
    fi
    PYTHONPATH="$src:$PWD/scripts:$PWD/diploid" uv run --with scipy python scripts/joint_bench.py "$mode" >> "$report"
done
cp "$report" diploid/results/joint/batch-repeat.csv
