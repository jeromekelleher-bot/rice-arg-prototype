"""Dense vs adaptive smoothing on changing ARGs and masked reference panels."""

import argparse
import csv
import time
from dataclasses import dataclass
from pathlib import Path
import numpy as np
import msprime
from adaptive import Adaptive, Mixture
from general import Chain, Matrix, Site, smooth


@dataclass
class Example:
    chain: Chain
    score: np.ndarray
    truth: np.ndarray


def masked(folder, name, target):
    data = np.load(folder / f"{name}.npz")
    typed = np.flatnonzero(data["typed"])
    # Use the same central slice for all targets in a dataset.
    start = (len(typed) - 256) // 2
    obs = typed[start : start + 256]
    gaps = obs[:-1][np.diff(obs) > 1]
    ids = np.sort(np.r_[obs, gaps + 1])
    hidden = ~data["typed"][ids]
    x = data["x"][ids]
    truth = data["truth"][target, ids]
    gl = np.eye(3)[truth]
    gl[hidden] = 1
    n = 64
    panel = np.load(folder / f"{name}.npy", mmap_mode="r")[ids, :n]
    e = np.where(hidden, 0, 0.08 if name == "rice" else 0.01)
    p = e[:, None] + (1 - 2 * e[:, None]) * panel
    sites = [Site(a, b) for a, b in zip(p, gl)]
    steps = [Matrix(s * np.eye(n) + (1 - s) / n) for s in np.exp(-np.diff(x))]
    return Example(Chain(np.ones(n) / n, sites, steps), hidden, truth)


def transition(tree, nodes, d, mode, rng):
    n = len(nodes)
    redraw = np.full((n, n), 1 / n)
    if mode == "weighted":
        redraw[:] = [tree.num_samples(u) for u in nodes]
        redraw /= redraw.sum(axis=1, keepdims=True)
    if mode == "random":
        redraw = rng.dirichlet(np.ones(n) * 0.2, n)
    stay = np.exp(-d)
    t = stay * np.eye(n) + (1 - stay) * redraw
    if mode == "hierarchical":
        for u in nodes:
            if tree.is_leaf(u):
                continue
            ids = np.flatnonzero([tree.is_descendant(v, u) for v in nodes])
            # All nested subtree projections commute with the uniform redraw.
            sub = t[:, ids]
            t[:, ids] = stay * sub + (1 - stay) * sub.mean(axis=1, keepdims=True)
    return t


def boundary(old, new, loss):
    b = np.equal.outer(old, new).astype(float)
    if not loss:
        b[b.sum(axis=1) == 0] = 1 / len(new)
    return b


def simulated(seed, mode):
    ts = msprime.sim_ancestry(
        13,
        sequence_length=25000,
        population_size=10000,
        recombination_rate=1e-8,
        random_seed=seed,
    )
    ts = msprime.sim_mutations(ts, rate=4e-8, model="binary", random_seed=seed + 100)
    truth = ts.genotype_matrix()[:, :2].sum(axis=1)
    ref = ts.simplify(ts.samples()[2:], filter_sites=False)
    rng = np.random.default_rng(seed + 200)
    steps = []
    sites = []
    hidden = []
    y = []
    old = None
    exit_step = None
    for tree in ref.trees():
        nodes = np.array(list(tree.nodes()))
        if old is not None:
            steps.append(Matrix(exit_step @ boundary(old, nodes, mode == "loss")))
        # Represent even site-free trees by a neutral event at the left boundary.
        sites.append(Site(np.zeros(len(nodes)), np.ones(3)))
        hidden.append(False)
        y.append(-1)
        prev = tree.interval.left
        for site in tree.sites():
            d = (site.position - prev) * 2e-5
            steps.append(Matrix(transition(tree, nodes, d, mode, rng)))
            prev = site.position
            calls = {}
            derived = {mut.node: int(mut.derived_state) for mut in site.mutations}
            for u in nodes:
                calls[u] = derived.get(
                    u, calls.get(tree.parent(u), int(site.ancestral_state))
                )
            panel = np.array([calls[u] for u in nodes])
            observed = site.id % 3 == 0
            e = 0.02 if observed else 0
            gl = np.eye(3)[truth[site.id]] if observed else np.ones(3)
            sites.append(Site(e + (1 - 2 * e) * panel, gl))
            hidden.append(not observed)
            y.append(truth[site.id])
        exit_step = transition(
            tree, nodes, (tree.interval.right - prev) * 2e-5, mode, rng
        )
        old = nodes
    initial = np.full(len(sites[0].p), 1 / len(sites[0].p))
    return Example(Chain(initial, sites, steps), np.array(hidden), np.array(y))


def measure(example, name, target):
    chain = example.chain
    ref = smooth(chain)
    hidden = example.score
    truth = example.truth[hidden]
    base = ref.gp[hidden] @ np.arange(3)
    for budget, cap in [
        (0, 2),
        (0, 4),
        (0, 8),
        (0.1, 16),
        (0.01, 16),
        (0.001, 16),
        (0.0001, 16),
    ]:
        policy = Adaptive(budget, cap)
        t = time.monotonic()
        result = smooth(chain, Mixture.start, policy)
        elapsed = time.monotonic() - t
        diff = abs(result.gp[hidden] - ref.gp[hidden]).sum(axis=1) / 2
        dose = result.gp[hidden] @ np.arange(3)
        ranks = [r.after for r in policy.history]
        bounds = [r.bound for r in policy.history]
        yield dict(
            dataset=name,
            target=target,
            events=len(chain.sites),
            scored=len(diff),
            links=len(ref.same),
            budget=budget,
            cap=cap,
            mean_k=np.mean(ranks),
            max_k=max(ranks),
            forced=sum(r.forced for r in policy.history),
            bound_max=max(bounds),
            bound_sum=sum(bounds),
            log_diff=result.log_likelihood - ref.log_likelihood,
            mean_tv=diff.mean(),
            max_tv=diff.max(),
            delta=np.sqrt(np.mean((base - dose) ** 2)),
            phase_mae=np.mean(abs(ref.same - result.same)) if len(ref.same) else "",
            rmse=np.sqrt(np.mean((truth - dose) ** 2)),
            ref_rmse=np.sqrt(np.mean((truth - base) ** 2)),
            seconds=elapsed,
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("dataset")
    parser.add_argument("target", type=int)
    args = parser.parse_args()
    if args.dataset in ("human", "rice", "sim"):
        example = masked(args.folder, args.dataset, args.target)
    else:
        example = simulated(args.target, args.dataset)
    out = args.folder / f"adaptive-{args.dataset}-{args.target}.csv"
    rows = list(measure(example, args.dataset, args.target))
    with open(out, "w") as file:
        writer = csv.DictWriter(file, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
