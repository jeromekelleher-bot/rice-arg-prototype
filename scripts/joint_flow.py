"""Measure posterior copying and event use on the rank-check subset."""

from itertools import product
import numpy as np
from joint_beagle import ab, designs, panel
from joint_report import save
from joint_model import Joint


def rows():
    for d, i in product(designs, range(70, 75)):
        a = panel(d, i)
        for src, ts in a.trees.items():
            engine = Joint(ts, lambda x: x * 4e-4 / 128, 4)
            for n in ab.densities:
                h = ab.hidden(a, n)
                g = 0.5 if n == 25 else 2
                for t, y in enumerate(a.y[::2] + a.y[1::2]):
                    q = np.where(h, -1, y)
                    args = (q, "hierarchy", g, g, 0.0005)
                    p = engine.predict(*args, trace=True)
                    ref = engine.predict(*args)
                    diff = abs(p.gp - ref.gp).max()
                    assert diff < 1e-9 and abs(p.logp - ref.logp) < 1e-9
                    np.testing.assert_allclose(p.same, ref.same, atol=1e-9, rtol=0)
                    assert p.flow.min() > -1e-9 and p.flow.max() < 1 + 1e-9
                    internal, forced, global_hits, local = p.flow.sum(axis=0)
                    yield [
                        d,
                        i,
                        src,
                        n,
                        t,
                        h.sum(),
                        internal / h.sum(),
                        forced,
                        global_hits,
                        local,
                        diff,
                    ]


if __name__ == "__main__":
    save(
        "flow.csv",
        "design replicate source markers target hidden internal forced global_intervals local_only_intervals max_diff",
        rows(),
    )
