import time

import numpy as np
from an_data import load
from an_kernel import Kernel, models

a = load("pilot", 2000)
solver = Kernel(a.ts, lambda p: np.interp(p, a.bp, a.hazard), a.alleles)
for model in models:
    t = time.thread_time()
    p = solver.run(a.q[:4], model, "global", 0.1, 1, 0.08).prediction
    k = ~a.typed
    print(
        model,
        len(solver.x),
        time.thread_time() - t,
        np.sqrt(np.mean(((p[::2] + p[1::2] - a.truth[:2])[:, k]) ** 2)),
        flush=True,
    )
