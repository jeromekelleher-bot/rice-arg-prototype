"""Measure all-node allele sums across an arm and exact small-window diploid contractions."""

import argparse
import csv
import itertools
from pathlib import Path
import resource
import time
import numpy as np
import tskit
import tsls
from overlay import Forest, Frame, Vector, mutation_vector
from prepare import ARM


def sweep(ts):
    # Every active node counts once, including internal nodes and unary chains.
    start = time.monotonic()
    total = 0
    alt = 0
    records = 0
    checks = 0
    check = ts.first()
    with Forest(ts) as forest:
        for site in ts.sites():
            forest.advance(site.position)
            allele = mutation_vector(site, "A")
            frame = forest.frame([allele])
            n = frame.mass.sum()
            a = frame.sums()[0]
            total += int(n)
            alt += int(a)
            records += len(frame.nodes)
            if site.id % 20000 == 0:
                check.seek(site.position)
                states = {m.node: m.derived_state for m in site.mutations}
                active = 0
                count = 0
                for u in check.nodes():
                    if check.parent(u) != -1 or check.num_children(u) > 0:
                        states.setdefault(
                            u, states.get(check.parent(u), site.ancestral_state)
                        )
                        active += 1
                        count += states[u] == "A"
                assert active == n and count == a
                checks += 1
    return dict(
        sites=ts.num_sites,
        trees=ts.num_trees,
        edges=ts.num_edges,
        active=total,
        records=records,
        a_count=alt,
        checks=checks,
        seconds=time.monotonic() - start,
    )


def weights(x):
    a = np.exp(x - x.max())
    return a / a.sum()


def window(ts, data, alleles, start, target):
    pos = data["pos"]
    stop = start + 2000
    sl = slice(start, stop)
    local = ts.keep_intervals([[pos[start], pos[stop]]], simplify=False)
    np.testing.assert_array_equal(local.sites_position, pos[sl])
    index = tsls.Index(local, alleles=alleles[sl])
    typed = data["typed"][sl]
    y = data["truth"][target, sl]
    x = data["x"][sl]
    r = -np.expm1(-np.diff(x, prepend=x[0]))
    mu = np.where(typed, 0.08, 0.0)
    het = np.flatnonzero(typed & (y == 1))
    assert len(het) == 2
    engine = tsls.AlleleProbabilities(index, model="tree_nodes")
    forward = tsls.Forward(index, model="tree_nodes")
    backward = tsls.Backward(index, model="tree_nodes")
    left = []
    right = []
    log_prefix = []
    hap = []
    t = time.monotonic()
    for bits in itertools.product((0, 1), repeat=2):
        query = np.where(typed, y // 2, -1).astype("i1")
        query[het] = bits
        p, z = engine.run(query, r, mu)
        hap.append(p[:, 1])
        log_prefix.append(np.log(z).cumsum())
        f = forward.run(query, r, mu)
        b = backward.run(query, r, mu, f.normalisation_factor)
        left.append(f)
        right.append(b)
    # Pair 00 with 11 and 01 with 10. Prefix and suffix are independent
    # orientation mixtures before conditioning on the hidden-site donor.
    logs = np.array(log_prefix)
    logs = logs[:2] + logs[3:1:-1]
    full = weights(logs[:, -1])
    oracle = np.zeros((len(y), 3))
    for j, w in enumerate(full):
        a, b = hap[j], hap[3 - j]
        oracle += w * np.column_stack(
            ((1 - a) * (1 - b), a * (1 - b) + (1 - a) * b, a * b)
        )
    setup = time.monotonic() - t
    pred = np.zeros_like(oracle)
    matrices = [x[j] for x in (left, right) for j in (0, 1, 3, 2)]
    active = []
    widths = []
    totals = []
    algebra = 0.0
    merge_time = 0.0
    local_l1 = []
    first_l1 = []
    posterior_tv = []
    phase = []
    t = time.monotonic()
    with Forest(local) as forest:
        for site in local.sites():
            i = site.id
            if typed[i]:
                continue
            forest.advance(site.position)
            vectors = [Vector(*mat.get_site(i)) for mat in matrices]
            vectors.append(mutation_vector(site, alleles[start + i, 1]))
            frame = forest.frame(vectors)
            active.append(frame.mass.sum())
            widths.append(len(frame.nodes))
            totals.append(sum(len(v.nodes) for v in vectors[:-1]))
            a = weights(logs[:, i])
            b = weights(logs[:, -1] - logs[:, i])
            tick = time.monotonic()
            pred[i] = frame.posterior(a, b)
            algebra += time.monotonic() - tick
            tick = time.monotonic()
            if i > het[1]:
                # A single hypothetical merge of the two left products, with
                # no propagation of previous merges. Normalised left vectors.
                first_l1.append(a[0] * a[1] * frame.l1(0, 1) * frame.l1(2, 3))
                # Anchor the labels at the latest heterozygote, as in general.py.
                frame.rows[[1, 3]] = frame.rows[[3, 1]]
                cost = a[0] * a[1] * frame.l1(0, 1) * frame.l1(2, 3)
                local_l1.append(cost)
                u = a @ frame.rows[:2]
                v = a @ frame.rows[2:4]
                reduced = Frame(
                    frame.nodes,
                    frame.above,
                    frame.mass,
                    np.vstack((u, v, frame.rows[4:])),
                )
                approx = reduced.posterior(np.ones(1), b)
                posterior_tv.append(abs(approx - pred[i]).sum() / 2)
            elif i > het[0]:
                # First homolog carries REF at the first het on the left,
                # and in suffix 00 on the right. Recover the relative phase.
                same = frame.dot(0, 4) * frame.dot(2, 6) * b[0]
                crossed = frame.dot(0, 5) * frame.dot(2, 7) * b[1]
                phase.append(same / (same + crossed))
            merge_time += time.monotonic() - tick
    elapsed = time.monotonic() - t
    error = np.max(abs(pred[~typed] - oracle[~typed]))
    assert error < 1e-9, error
    phase_error = max(abs(np.array(phase) - full[0]), default=0.0)
    assert phase_error < 1e-9, phase_error
    small = np.array(local_l1) <= 0.001
    return dict(
        start=start,
        target=target,
        trees=local.num_trees,
        typed=int(typed.sum()),
        hidden=int((~typed).sum()),
        active=np.mean(active),
        records=np.mean(totals) / 8,
        union=np.mean(widths),
        max_diff=error,
        phase_same=full[0],
        setup=setup,
        overlay_and_gp=elapsed - merge_time,
        extra_time=merge_time,
        phase_checks=len(phase),
        max_phase_diff=phase_error if phase else "",
        candidates=len(local_l1),
        accepted=int(small.sum()),
        first_accepted=int((np.array(first_l1) <= 0.001).sum()),
        median_l1=np.median(local_l1),
        median_first_l1=np.median(first_l1),
        max_tv_accepted=max(np.array(posterior_tv)[small], default=""),
        max_tv_any=max(posterior_tv, default=""),
        gp=algebra,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("start", type=int)
    parser.add_argument("target", type=int, nargs="?")
    args = parser.parse_args()
    ts = tskit.load(Path("../../rice-data/run/dev") / ARM / "result.trees")
    if args.start == -1:
        row = sweep(ts)
    else:
        data = dict(np.load(args.folder / "rice.npz"))
        alleles = np.load(Path("../work/weights") / (ARM + ".npz"))["alleles"]
        row = window(ts, data, alleles, args.start, args.target)
    row["rss_mib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
    print(row, flush=True)
    with (args.folder / f"forest-{args.start}.csv").open("w") as f:
        writer = csv.DictWriter(f, fieldnames=row, lineterminator="\n")
        writer.writeheader()
        writer.writerow(row)
