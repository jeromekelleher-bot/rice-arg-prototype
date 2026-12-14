#!/usr/bin/env bash
# The large indexes are constructed one at a time. Each process exits to
# release its complete index before loading the next chromosome arm.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
export PYTHONPATH="${TSLS:-../../tskit-dev/tsls}"
impute() {
    uv run --no-project --python work/a2/bin/python python scripts/weights_run.py "$@"
}
for arm in chr2-left-t24 chr2-right-t40 chr3-left-t34 chr3-right-t30; do
    impute --arm "$arm" --workers 2 --limit 1 ibs-pool110-tree_nodes ibs-uniform-tree_nodes
    if [[ $arm == chr2-right-t40 || $arm == chr3-left-t34 ]]; then
        impute --arm "$arm" --workers 2 --limit 1 --rematch ibs-pool110-tree_nodes ibs-uniform-tree_nodes
    fi
done
for arm in chr2-left-t24 chr2-right-t40 chr3-left-t34 chr3-right-t30; do
    impute --arm "$arm" --workers "${WORKERS:-3}" ibs-uniform-tree_nodes
done
impute --arm chr2-right-t40 --workers "${WORKERS:-3}" --rematch ibs-uniform-tree_nodes
impute --arm chr3-left-t34 --workers "${WORKERS:-3}" --rematch ibs-uniform-tree_nodes
uv run --no-project --python work/a2/bin/python python scripts/weights_verify.py
uv run --no-project --python work/a2/bin/python python scripts/weights_metrics.py
