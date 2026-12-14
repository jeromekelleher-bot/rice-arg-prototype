#!/usr/bin/env bash
# Run after the gap study in the same checkout.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
py=work/a2/bin/python
mkdir -p work/subtrees results/pilot-100k/subtrees
g++ -O3 -march=native -ffast-math -shared -fPIC scripts/weighted_ls.cpp -o work/subtrees/weighted.so
for stage in prepare native weighted pool votes; do
    "$py" scripts/subtree_rice.py "$stage"
done
work/gap/sim/bin/python scripts/subtree_sim.py
"$py" scripts/subtree_summary.py
