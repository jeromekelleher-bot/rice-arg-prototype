#!/bin/bash
# Run only after recording the feasibility decision in the study log.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
src=${TSLS:-$PWD/../../tskit-dev/tsls}
export PYTHONPATH="$src:$PWD/scripts:$PWD/diploid"
for arm in chr2-right-t40 chr2-left-t24 chr3-right-t30 chr3-left-t34; do
    log=work/dip48/cohort-$arm.log
    if [[ -s "$log" ]]; then
        mv "$log" "$log.$(date -u +%s)"
    fi
    uv run --no-project work/a2/bin/python scripts/dip48_arm.py "$arm" \
        --rank 2 --workers 4 --forecast results/dip48/forecast.json "$@" >"$log"
    tail -1 "$log"
done
uv run --no-project work/a2/bin/python scripts/dip48_cohort.py validate
