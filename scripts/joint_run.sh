#!/bin/bash
# Run from the repository root with the documented environments.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
export PYTHONPATH="$PWD/scripts:$PWD/diploid"
export UV_PYTHON="${UV_PYTHON:-$PWD/work/a2/bin/python}"
export TSLS_JOINT="${TSLS_JOINT:-$PWD/../../tskit-dev/tsls-joint}"
export SIM_PYTHON="${SIM_PYTHON:-$PWD/work/gap/sim/bin/python}"
echo '7319f4af9638be05c18dcc1bfb8fb41a58a09293507ebf0d54617d0e40df5a70  work/beagle.jar' | sha256sum -c
mkdir -p diploid/results/joint work/allnodes
make -C diploid all
scripts/joint_build.sh

experiment() {
    uv run --with scipy python "scripts/joint_$1.py" "${@:2}"
}

# The simulation environment has the SampleData API used by PR 19.
uv run --python "$SIM_PYTHON" --with scipy python scripts/joint_sim.py --training
experiment beagle 0 10
experiment eval train 0 10
experiment report train
experiment beagle 10 40
experiment eval dev 10 40
experiment report dev 10 40
uv run --python "$SIM_PYTHON" --with scipy python scripts/joint_sim.py
experiment beagle 70 100
experiment eval confirm 70 100
experiment report confirm 70 100
experiment sensitivity
experiment rank
experiment flow
export PYTHONPATH="$TSLS_JOINT:$PYTHONPATH"
experiment native
experiment contrasts
experiment ablation
experiment adaptive
experiment ablation --adaptive
experiment strata
experiment growth
experiment transfer
experiment growth_tips
uv run --python "$SIM_PYTHON" --with scipy python scripts/joint_growth_inferred.py
uv run --python "$SIM_PYTHON" --with scipy python scripts/joint_growth_inferred.py --donors 2048
experiment summary
if [[ "${1:-}" == "--rice" ]]; then
    experiment rice distal 2000 4 hierarchy 3 5
    experiment rice distal 10000 4 hierarchy {0..7}
    experiment rice pilot 10000 4 hierarchy {0..7}
    experiment rice distal 100000 4 hierarchy 3 5
    experiment rice pilot 100000 4 hierarchy 3 5
    experiment rice chr3-right-t30 0 2 hierarchy 3
    experiment rice_report
    experiment rice_adaptive
    experiment rice chr3-right-t30 0 2 hierarchy 3 --tolerance 0.001
    cp work/joint/adaptive-chr3-right-t30-1222077-2-hierarchy-3.csv diploid/results/joint/adaptive-arm.csv
    scripts/joint_partition.sh
fi
