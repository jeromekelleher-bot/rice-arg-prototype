#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
src=${TSLS:-$PWD/../../tskit-dev/tsls}
base=${BASELINE:-$PWD/../../tskit-dev/tsls-base48}
for build in "$base" "$src" "$src" "$base" "$base" "$src"; do
    PYTHONPATH="$build:$PWD/scripts" uv run --no-project work/a2/bin/python - <<'PY'
import hashlib
import time
import numpy as np
import tsls
import an_data
a=an_data.load("pilot",10000)
solver=tsls.AlleleProbabilities(tsls.Index(a.ts,alleles=a.alleles),model="conserving")
rho=-np.expm1(-np.diff(3*a.x,prepend=3*a.x[0]))
query=np.where(a.typed,a.q[6],-1)
solver.run(query,rho,.04)
start=time.process_time()
for _ in range(10):
    p,c=solver.run(query,rho,.04)
print(tsls.__file__,(time.process_time()-start)/10,hashlib.sha256(p.tobytes()+c.tobytes()).hexdigest())
PY
done
