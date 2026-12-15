#!/bin/bash
# Run after preparing the two environments documented in BREAKPOINTS.md.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
ti=${TSINFER:-$PWD/../../tskit-dev/tsinfer}
solver=${TSLS_JOINT:-$PWD/../../tskit-dev/tsls-joint}
sim=${SIM_PYTHON:-$PWD/work/gap/sim/bin/python}
paths="$PWD/scripts:$PWD/diploid"
score() {
    PYTHONPATH="$solver:$paths" uv run --python "$sim" --with scipy python "scripts/joint_$1.py" "${@:2}"
}
infer() {
    PYTHONPATH="$ti:$ti/tests:$paths" uv run --python "$ti/.venv/bin/python" python scripts/joint_breakpoints.py "$@"
}
score breakpoint_scores
infer map flat pc root pars low high --output breakpoint-source
modes=(map-ties map-middle map-shared map-pair flat-middle flat-shared flat-pair)
infer "${modes[@]}" --output breakpoint-moves
infer rootpars
score breakpoint_scores true map flat pc --output breakpoint-base
score breakpoint_scores root pars low high --output breakpoint-controls
score breakpoint_scores rootpars --output breakpoint-combined
score breakpoint_scores "${modes[@]}" --output breakpoint-resolved
score breakpoint_scores true snapped map map-shared pars root unary --output breakpoint-diagnostics
score breakpoint_strata
PYTHONPATH="$ti:$ti/tests:$paths" uv run --python "$ti/.venv/bin/python" python scripts/joint_refine.py
score breakpoint_scores forward reverse --output breakpoint-refined
score breakpoint_scores oracle --output breakpoint-oracle
score breakpoint_scores --donors 2048
infer map map-shared --donors 2048 --output breakpoint-large-moves
infer root pars rootpars --donors 2048
score breakpoint_scores root pars rootpars --donors 2048 --output breakpoint-large-controls
score breakpoint_scores map map-shared --donors 2048 --output breakpoint-large
score breakpoint_summary
