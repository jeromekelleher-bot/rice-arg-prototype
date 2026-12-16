#!/bin/bash
# Single-thread instrumentation on a disposable copy of 78b95a0.
set -euo pipefail
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
src=${TSLS:-$PWD/../../tskit-dev/tsls}
git -C "$src" archive "${REV:-78b95a0}" | tar -C "$tmp" -x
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
static double elapsed[3][9], visits[3][9];
static int stage;
static double tick(void){return (double)clock()/CLOCKS_PER_SEC;}
"""+s[a:]
for i,name in enumerate(["move","transition","observe","decode","posterior","snapshot"] + (["gap_forward","gap_reverse","materialise"] if "tsls_diploid_gap_forward(" in s else [])):
    a=s.index("\n{",s.index("\ntsls_diploid_"+name+"("))+2
    b=s.index("\n}",a)
    end=s.rfind("    return ",a,b)
    if end<0: end=b
    s=s[:a]+"\n    double before=tick();"+s[a:end]+f"\n    elapsed[stage][{i}]+=tick()-before; visits[stage][{i}]+=self->state.num_likelihood_nodes;\n"+s[end:]
s=s.replace("        start = ((end - 1) / block)", "        stage=1;\n        start = ((end - 1) / block)").replace("        for (j = end - 1; j >= start; j--) {","        stage=2;\n        for (j = end - 1; j >= start; j--) {")
a=s.rindex("    tsls_state_clear_probabilities(state);")
s=s[:a]+'''    fprintf(stderr,"donors %zu width %zu slots %zu\\n",self->max_donors,self->width,self->PROFILE_SLOTS);
    for(int i=0;i<3;i++) for(int j=0;j<9;j++)
        fprintf(stderr,"%d %d %.6f %.0f\\n",i,j,elapsed[i][j],visits[i][j]);
'''+s[a:]
s=s.replace("self->PROFILE_SLOTS","self->num_snapshots" if "self->num_snapshots" in s else "2*self->block_size")
s=s.replace("        checkpoint--;","        stage=1; checkpoint--;").replace("        for (e = end - 1;", "        stage=2; for (e = end - 1;")
p.write_text(s)
PY
uv run --no-project "$src/.venv/bin/python" setup.py build_ext -i >build.log
)
PYTHONPATH="$tmp:$PWD/scripts" OPENBLAS_NUM_THREADS=1 uv run --no-project work/a2/bin/python - <<'PY'
import numpy as np
import tsls
import an_data
a=an_data.load("pilot",2000)
alg=tsls.Diploid(tsls.Index(a.ts,alleles=a.alleles),model="conserving")
alg.run(np.where(a.typed,a.truth[3],-1),-np.expm1(-np.diff(3*a.x,prepend=3*a.x[0])),.04,rank=4)
PY
