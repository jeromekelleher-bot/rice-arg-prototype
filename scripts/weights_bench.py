"""Benchmark unweighted runs against the installed release in another process."""

import resource
import time

import numpy as np
import tskit
import tsls
from weights_run import base, inputs, pilot

data, panels, cm, first, inv = inputs(pilot)
ts = tskit.load(base / pilot / "result.trees")
idx = tsls.Index(ts, alleles=data["alleles"])
h = data["queries"].reshape(-1, len(cm))[first]
r = -np.expm1(-np.diff(cm * 0.04 * 3e6 / ts.num_samples, prepend=0))
engine = tsls.AlleleProbabilities(idx, model="tree_nodes")
ref = np.load("work/gap/tree-nam,1.7534549252825783e-5,0.08.npy")
print("version,query,cpu,wall,kib,max_difference", flush=True)
for j in range(3):
    start = time.monotonic()
    t = time.process_time()
    p = np.zeros(ts.num_sites)
    for i in inv[2 * j : 2 * j + 2]:
        p += engine.run(h[i], r, 0.08)[0][:, 1]
    delta = np.max(np.abs(p - ref[j]))
    assert delta < 1e-6
    print(
        tsls.__version__,
        j,
        time.process_time() - t,
        time.monotonic() - start,
        resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        delta,
        sep=",",
        flush=True,
    )
