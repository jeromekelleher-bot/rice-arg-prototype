#!/usr/bin/env bash
# Run after weights_inputs, weights_select, weights_carriers and weights_tune.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
export PYTHONPATH="${TSLS:-../../tskit-dev/tsls}"
run_python() {
    uv run --no-project --python work/a2/bin/python python "$@"
}
for arm in chr2-left-t24 chr2-right-t40 chr3-left-t34 chr3-right-t30; do
    run_python scripts/weights_project.py --arm "$arm" --workers "${WORKERS:-2}" \
        ibs-fixed ibs-pool110 seed-pool110 ibs-pool110-2-0.12-0
done
run_python scripts/weights_metrics.py
