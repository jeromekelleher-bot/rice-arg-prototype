"""Decode the final sample group from the tsinfer ancestor index."""

import argparse
import concurrent.futures
import threading
import time
import tomllib

import numpy as np
import tsls
from ancestor_path import Index, Path, allele_table, checkpoint, folder
from path_groups import cache
from tsinfer.matching import recombination_probabilities

mu = 1e-20
models = {
    "stock": (1, 0),
    "medoid": (1, 0),
    "seeded": (1, 0),
    "uniform": (1, 0),
    "slow": (0.1, 0),
    "fast": (3.1, 0),
    # Interpolate on the log scale using total full-data switch counts.
    "matched": (3.1 ** ((6385 - 6192) / (6540 - 6192)), 0),
    "local": (0.1, 3),
    "split": (0.1, 0.9),
}


def recombination(pos):
    cfg = tomllib.loads((folder / "uniform/run.toml").read_text())
    return recombination_probabilities(
        cfg["match"]["sources"]["rice"]["recombination_rate"], pos.astype(float)
    )


def decode(hmm, h, pos, r, seed, *, medoid=False):
    options = {"tie_break": "medoid"} if medoid else {"seed": seed}
    match = hmm.run(h, r, mu, **options)
    order = np.argsort(match.left)
    idx = order[np.searchsorted(match.left[order], pos, side="right") - 1]
    assert np.all((match.left[idx] <= pos) & (pos < match.right[idx]))
    parent = match.parent[idx]
    return Path(parent.astype("i4"), np.nan, 0)


def query_data(mask):
    data = np.load(cache / "targets.npz")
    q = data["truth"]
    if mask:
        q[:, data["hidden"]] = -1
    return q, data["pos"]


def run(method, mask, limit, workers):
    out = cache / (method + ("-masked" if mask else "-full"))
    out.mkdir(exist_ok=True)
    jobs = [j for j in range(limit) if not (out / f"{j}.npz").exists()]
    if not jobs:
        return
    q, pos = query_data(mask)
    r = recombination(pos)
    g, l = models[method]
    stock = method in ["stock", "medoid", "slow", "fast", "matched", "seeded"]
    if stock:
        ts = checkpoint()
        native = tsls.Index(ts, alleles=np.asarray(allele_table(ts), dtype=object))
        r = -np.expm1(g * np.log1p(-r))
    else:
        index = Index()
        np.testing.assert_array_equal(index.pos, pos)
    local = threading.local()
    start = time.monotonic()

    def match(j):
        if stock and not hasattr(local, "engine"):
            local.engine = tsls.Viterbi(native)
        begin = time.thread_time()
        if stock:
            answer = decode(
                local.engine,
                q[j],
                pos,
                r,
                j + 1 if method == "seeded" else None,
                medoid=method == "medoid",
            )
        else:
            answer = index.decode(q[j], r, g, l, mu)
        elapsed = time.thread_time() - begin
        tmp = out / f"{j}.tmp.npz"
        np.savez(
            tmp, path=answer.parent, score=answer.score, links=answer.links, cpu=elapsed
        )
        tmp.replace(out / f"{j}.npz")
        if j == jobs[0] or j % 10 == 9:
            print(out, j, elapsed, time.monotonic() - start, answer.links, flush=True)

    with concurrent.futures.ThreadPoolExecutor(workers) as pool:
        list(pool.map(match, jobs))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("method", choices=models)
    parser.add_argument("--mask", action="store_true")
    parser.add_argument("--limit", type=int, default=100)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    run(args.method, args.mask, args.limit, args.workers)
