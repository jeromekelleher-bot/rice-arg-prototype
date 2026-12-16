#!/bin/bash
# Single-thread instrumentation on a disposable copy of bc84723.
set -euo pipefail
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
src=${TSLS:-$PWD/../../tskit-dev/tsls-hier}
git -C "$src" archive bc84723 | tar -C "$tmp" -x
rmdir "$tmp/git-submodules/tskit"
ln -s "$src/git-submodules/tskit" "$tmp/git-submodules/tskit"
cp "$src/tsls/_version.py" "$tmp/tsls/"
(
cd "$tmp"
uv run --no-project --python "$src/.venv/bin/python" python - <<'PY'
from pathlib import Path
p=Path("lib/hmm.c")
s=p.read_text()
a=s.index("/* Update membership only")
s=s[:a]+"""
#include <time.h>
#include <stdio.h>
static double trans, obs, replay;
static double tick(void){return (double)clock()/CLOCKS_PER_SEC;}
"""+s[a:]
for func,counter in [("diploid_transport","trans"),("tsls_diploid_observe","obs"),("tsls_diploid_decode","obs"),("tsls_diploid_posterior","obs")]:
    a=s.index("\n{",s.index("\n"+func+"("))+2
    b=s.index("\n}",a)
    end=s.rfind("    return ",a,b)
    if end<0: end=b
    s=s[:a]+"\n    double before=tick();"+s[a:end]+f"\n    {counter}+=tick()-before;\n"+s[end:]
s=s.replace("        start = ((end - 1) / block)", "        double tic=tick();\n        start = ((end - 1) / block)").replace("        for (j = end - 1; j >= start; j--) {","        replay+=tick()-tic;\n        for (j = end - 1; j >= start; j--) {")
s=s.replace("    self->map = map;", "    trans=obs=replay=0;\n    self->map = map;")
s=s.replace("    self->map = NULL;",'''    fprintf(stderr,"%zu,%zu,%zu,%.9g,%.9g,%.9g\\n",self->max_donors,self->width,2*self->block_size*self->max_donors*(sizeof(tsk_id_t)+self->width*sizeof(double)),trans,obs,replay);
    self->map = NULL;''')
p.write_text(s)
PY
uv run --no-project --python "$src/.venv/bin/python" python setup.py build_ext -i >build.log
)
export PYTHONPATH="$tmp:$PWD/scripts:$PWD/diploid"
uv run --with scipy python - <<'PY'
import numpy as np
import tsls
import an_data
a=an_data.load("pilot",1000)
idx=tsls.Index(a.ts,alleles=a.alleles)
alg=tsls.Diploid(idx,model="conserving")
for rank in [2,4]:
    for f in [0,.5]:
        alg.run_map(np.where(a.typed,a.truth[3],-1),a.bp,3*a.hazard,.04,local_fraction=f,rank=rank)
PY
