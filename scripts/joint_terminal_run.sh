#!/bin/bash
# Environments as in BREAKPOINTS.md, using tsls 7ce0fff and tsinfer bd4086e.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
ti=${TSINFER:-$PWD/../../tskit-dev/tsinfer}
solver=${TSLS_JOINT:-$PWD/../../tskit-dev/tsls-joint}
sim=${SIM_PYTHON:-$PWD/work/gap/sim/bin/python}
paths="$PWD/scripts:$PWD/diploid"
terminal_score() {
    PYTHONPATH="$solver:$paths" uv run --python "$sim" --with scipy python "$@"
}
terminal_infer() {
    PYTHONPATH="$ti:$ti/tests:$paths" uv run --python "$ti/.venv/bin/python" python "$@"
}
mkdir -p work/joint/{terminal,loss}
terminal_score -c 'from joint_loss import simulate
for i in range(701,713):
    simulate(2048,250000,i,growth=i<=706)
for i in range(801,805):
    simulate(2048,2000000,i)
for i in range(901,909):
    simulate(2048,1000000,i,growth=i<=904)'
original=({701..712} {801..804})
all=("${original[@]}" {901..908})
terminal_infer scripts/joint_loss_infer.py "${all[@]}"
terminal_infer scripts/joint_terminal_infer.py "${original[@]}"
terminal_score scripts/joint_terminal_truth.py "${all[@]}"
terminal_score scripts/joint_terminal.py map terminal true --seeds "${all[@]}"
terminal_score scripts/joint_terminal.py omit --seeds "${original[@]}"
terminal_score scripts/joint_terminal_report.py
