"""Recheck the pilot on the final build and compare independent selectors."""

import time

import numpy as np
import tskit
import tsls
from weights_metrics import write
from weights_run import base, inputs, pilot, root, schedule
from weights_select import select


def check():
    data, panels, cm, first, inv = inputs(pilot)
    ts = tskit.load(base / pilot / "result.trees")
    recomputed = select(ts, data)
    np.testing.assert_array_equal(recomputed["inverse"], inv)
    np.testing.assert_array_equal(recomputed["ibs"], panels["ibs"])
    idx = tsls.Index(ts, alleles=data["alleles"])
    engine = tsls.AlleleProbabilities(idx, model="tree_nodes")
    h = data["queries"].reshape(-1, len(cm))[first]
    r = -np.expm1(-np.diff(cm * 0.04 * 3e6 / ts.num_samples, prepend=0))
    records = []
    for mode, name in [
        ("fixed", "pool110"),
        ("pool1", "refresh"),
        ("union", "union"),
        ("mix0.1", "0.1"),
    ]:
        expected = np.load(root.parent / "subtrees" / f"ibs-{name}.npy")
        for i in inv[:2]:
            t = time.process_time()
            w = schedule(
                idx, panels["ibs"][i], panels["centers"], data["pos"], mode, cm
            )
            pre = time.process_time()
            p, _ = engine.run(h[i], r, 0.08, copying_weights=w)
            dt = time.process_time() - pre
            err = np.max(abs(p[:, 1] - expected[i]))
            assert err < 1e-6
            records.append(
                dict(
                    mode=mode,
                    query=i,
                    prepare_s=pre - t,
                    run_s=dt,
                    error=err,
                    **engine._stats(),
                )
            )
            print(records[-1], flush=True)
    write("confirmation", records)


if __name__ == "__main__":
    check()
