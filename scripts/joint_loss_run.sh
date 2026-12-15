#!/bin/bash
# Use the two Python environments in diploid/BREAKPOINTS.md.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
ti=${TSINFER:-$PWD/../../tskit-dev/tsinfer}
solver=${TSLS_JOINT:-$PWD/../../tskit-dev/tsls-joint}
sim=${SIM_PYTHON:-$PWD/work/gap/sim/bin/python}
paths="$PWD/scripts:$PWD/diploid"
cache=work/joint/loss
score_loss() {
    PYTHONPATH="$solver:$paths" uv run --python "$sim" --with scipy python "scripts/joint_loss$1.py" "${@:2}"
}
score_loss ""
PYTHONPATH="$ti:$ti/tests:$paths" uv run --python "$ti/.venv/bin/python" python scripts/joint_loss_infer.py {401..404} {501..524} {601..624} {701..712} {801..804}
score_loss "" true map raw --seeds {401..404} > "$cache/large.csv"
score_loss "" true map recent ancient random pars unary raw --seeds {501..524} > "$cache/main.csv"
score_loss "" keep-donor keep-target keep-young keep-old --seeds {501..524} > "$cache/unaries.csv"
score_loss "" split-recent split-ancient split-map silent extend-true extend-map --seeds {501..524} > "$cache/identity.csv"
score_loss "" tip-map clone-map bottom top tip-true --seeds {501..523..2} > "$cache/mechanism.csv"
score_loss "" true map recent ancient keep-donor raw extend-map split-recent split-ancient --seeds {601..624} > "$cache/phase.csv"
PYTHONPATH="$solver:$paths" uv run --python "$sim" --with scipy python scripts/joint_projection.py {601..624} {501..524..2} > "$cache/project.csv"
PYTHONPATH="$solver:$paths" uv run --python "$sim" --with scipy python scripts/joint_rotations.py {501..523..2} > "$cache/rotations.csv"
score_loss "" tip-map clone-map --seeds {502..524..2} > "$cache/even.csv"
score_loss _transfer {201..206} > "$cache/transfer.csv"
score_loss "" map tip-map clone-map true --seeds {701..712} > "$cache/check.csv"
score_loss "" map tip-map true --seeds {801..804} > "$cache/long.csv"
score_loss _report
