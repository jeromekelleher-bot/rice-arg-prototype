"""Run upstream tsls as-is. Use only allele probabilities for model comparisons."""

import argparse
import concurrent.futures
import itertools
import json
import threading
import time

import numpy as np
import tsls
from an_data import cache, dev, load

grid = list(
    itertools.product(
        ["tree_nodes", "conserving", "all_nodes"],
        ["nam", "physical"],
        [0.03, 0.1, 0.3, 1, 3, 10, 30],
        [0.001, 0.005, 0.01, 0.02, 0.04, 0.08, 0.12, 0.2],
    )
)


def rates(panel, index, model, coord, g):
    x = panel.x if coord == "nam" else panel.physical
    r = -np.expm1(-g * np.diff(x, prepend=x[0]))
    if model == "all_nodes":
        ratio = panel.ts.num_nodes / np.median(index.num_tree_nodes)
        r = ratio * r / (1 - r + ratio * r)
    return r


def run(name, size, settings, n, workers, tag):
    a = load(name, size)
    idx = tsls.Index(a.ts, alleles=a.alleles)
    hidden = ~a.typed
    folder = cache / tag / name
    folder.mkdir(exist_ok=True, parents=True)
    loc = threading.local()
    q = a.q[: 2 * n]
    r = rates(a, idx, "all_nodes", "nam", 1)
    rt = tsls.recombination_probability(
        tsls.switch_odds(r, a.ts.num_nodes), idx.num_tree_nodes
    )
    p = tsls.AlleleProbabilities(idx, model="all_nodes").run(q[0], r, 0.08)[0]
    v = tsls.AlleleProbabilities(idx, model="tree_nodes").run(q[0], rt, 0.08)[0]
    diff = float(np.max(abs(p - v)))
    print(
        name,
        len(hidden),
        hidden.sum(),
        "matched",
        diff,
        "beagle",
        np.sqrt(((a.beagle[:n, hidden] - a.truth[:n, hidden]) ** 2).mean()),
        flush=True,
    )
    assert diff < 1e-7

    def compute(args):
        model, coord, g, mu = args
        dest = folder / f"{model}-{coord}-{g:g}-{mu:g}.json"
        if dest.exists():
            return
        if getattr(loc, "model", None) != model:
            loc.engine = tsls.AlleleProbabilities(idx, model=model)
            loc.model = model
        t = time.thread_time()
        r = rates(a, idx, model, coord, g)
        pred = np.stack([loc.engine.run(h, r, mu)[0][:, 1] for h in q])
        d = pred[::2] + pred[1::2]
        mse = np.mean((d[:, hidden] - a.truth[:n, hidden]) ** 2, axis=1)
        assert np.isfinite(mse).all()
        dest.with_suffix(".tmp").write_text(
            json.dumps(
                {
                    "model": args,
                    "mse": mse.tolist(),
                    "cpu": time.thread_time() - t,
                    "equivalence": diff,
                }
            )
        )
        dest.with_suffix(".tmp").replace(dest)

    start = time.monotonic()
    with concurrent.futures.ThreadPoolExecutor(workers) as pool:
        for i, _ in enumerate(pool.map(compute, settings)):
            if i % 24 == 0:
                print(i, time.monotonic() - start, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("--name", choices=dev, nargs="+", default=dev)
    args = parser.parse_args()
    for name in args.name:
        run(name, 10000, grid, 2, args.workers, "screen")
