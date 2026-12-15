#!/bin/bash
# Count the exact tile widths using a disposable, partition-only extension.
# This build emits no usable predictions. Never install it.
set -euo pipefail
src=${TSLS_JOINT:-$PWD/../../tskit-dev/tsls-joint}
export UV_PYTHON=${UV_PYTHON:-$PWD/work/a2/bin/python}
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cp "$src"/{setup.py,_tslsmodule.c} "$tmp"
cp -r "$src/lib" "$tmp"
ln -s "$src/git-submodules" "$tmp/git-submodules"
sed -i '1i#include <cstdio>' "$tmp/lib/joint.cpp"
sed -i '/std::vector<Array> check(slots);/r scripts/joint_partition.inc' "$tmp/lib/joint.cpp"
grep -q 'joint-widths.csv' "$tmp/lib/joint.cpp"
(
    cd "$tmp"
    uv run --with setuptools --with numpy python setup.py build_ext --inplace > build.log
)
export PYTHONPATH="$tmp:$src:$PWD/scripts:$PWD/diploid"
uv run --with scipy python - <<'PY'
import numpy as np
import tsls
import an_data

a = an_data.load("chr3-right-t30", None)
idx = tsls.Index(a.ts, alleles=a.alleles)
tsls.diploid(idx, np.where(a.typed, a.truth[3], -1), 3 * a.hazard,
             0.04, positions=a.bp, rank=2, block_size=96)
PY
mv work/joint/joint-widths.csv diploid/results/joint/widths.csv
