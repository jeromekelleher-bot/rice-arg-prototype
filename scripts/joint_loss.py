"""Interventions on the simulated donor genealogy."""

import argparse
from pathlib import Path
import msprime
import tskit
import numpy as np
import tsls

cache = Path("work/joint/loss")


def simulate(n, length, seed, growth=True, full=False, targets=8):
    demography = msprime.Demography()
    if growth:
        demography.add_population(initial_size=1e6, growth_rate=np.log(100) / 200)
        demography.add_population_parameters_change(
            time=200, initial_size=10000, growth_rate=0
        )
    else:
        demography.add_population(initial_size=10000)
    ts = msprime.sim_ancestry(
        n // 2 + targets,
        demography=demography,
        sequence_length=length,
        recombination_rate=1e-8,
        random_seed=seed,
        coalescing_segments_only=not full,
    )
    ts = msprime.sim_mutations(
        ts, rate=1.25e-8, model="binary", random_seed=seed + 1000
    )
    ts.dump(cache / f"{seed}-full.trees")
    ref = ts.simplify(ts.samples()[2 * targets :], filter_sites=False)
    ac = ref.genotype_matrix().sum(axis=1)
    keep = (ac > 0) & (ac < n)
    ref = ref.delete_sites(np.flatnonzero(~keep))
    ref.dump(cache / f"{seed}-true.trees")
    np.save(
        cache / f"{seed}.npy",
        ts.genotype_matrix(samples=ts.samples()[: 2 * targets])[keep].T.reshape(
            targets, 2, -1
        ),
    )
    print(seed, ts.num_nodes, ref.num_nodes, ref.num_trees, ref.num_sites, flush=True)


def metrics(ts, seed, mode, targets, donors):
    np.testing.assert_array_equal(ts.genotype_matrix(), donors)
    n = ts.num_samples
    ac = donors.sum(axis=1)
    common = np.flatnonzero(np.minimum(ac, n - ac) >= 0.05 * n)
    idx = tsls.Index(ts, alleles=["0", "1"])
    y = targets.sum(axis=1)
    masks = [("dense", 4, 4), ("sparse", 12, 1)]
    if n == 128:
        masks = [("thin", 20, 1)]
    for mask, stride, g in masks:
        typed = np.zeros(len(ac), bool)
        typed[common[::stride]] = True
        calls = np.where(typed, y, -1)
        results = tsls.diploid(idx, calls, ts.sites_position * (g * 4e-4 / n), 0.0005)
        if n == 128:
            np.save(
                cache / f"{seed}-{mode}-phase.npy",
                np.concatenate([p.same_phase for p in results]),
            )
        dosage = np.stack([p.dosage for p in results])
        loss = np.square(dosage - y)
        loss[:, typed] = 0
        if n == 512 and mode in ("true", "map"):
            np.save(cache / f"{seed}-{mode}-{mask}-loss.npy", loss)
            np.save(
                cache / f"{seed}-{mode}-{mask}-phase.npy",
                np.concatenate([p.same_phase for p in results]),
            )
        rare = np.minimum(ac, n - ac) < 0.05 * n
        links = switches = 0
        brier = 0
        for i, p in enumerate(results):
            same = np.diff(targets[i, 0, typed & (y[i] == 1)]) == 0
            switches += np.sum(same != (p.same_phase >= 0.5))
            links += len(same)
            brier += np.square(same - p.same_phase).sum()
        row = [
            seed,
            n,
            mode,
            mask,
            ts.num_nodes,
            ts.num_trees,
            ts.num_mutations,
            len(y) * (~typed).sum(),
            loss.sum(),
            loss[:, rare].sum(),
            links,
            switches,
            brier,
        ]
        yield row
        if n == 2048:
            single = np.minimum(ac, n - ac) == 1
            if seed >= 701:
                np.save(
                    cache / f"{seed}-{mode}-{mask}-single.npy", loss[:, single].sum()
                )
            if mode == "map" or (mode == "true" and seed >= 801):
                # Singleton sites cannot be typed under the common marker mask.
                prediction = halve_minor_dosage(dosage[:, single], ac[single], n)
                loss[:, single] = np.square(prediction - y[:, single])
                label = "half" if mode == "map" else "true-half"
                yield [
                    seed,
                    n,
                    label,
                    mask,
                    *row[4:8],
                    loss.sum(),
                    loss[:, rare].sum(),
                    links,
                    switches,
                    brier,
                ]


def halve_minor_dosage(dosage, ac, n):
    """Halve the expected count of the minor allele in either orientation."""
    return dosage / 2 + (ac > n / 2)


def run(seeds, modes):
    for seed in seeds:
        ref = tskit.load(cache / f"{seed}-true.trees")
        targets = np.load(cache / f"{seed}.npy")
        donors = ref.genotype_matrix()
        for mode in modes:
            ts = transform(ref, seed, mode, donors)
            np.testing.assert_array_equal(ts.sites_position, ref.sites_position)
            for row in metrics(ts, seed, mode, targets, donors):
                print(*row, sep=",", flush=True)


def transform(ref, seed, mode, donors):
    if mode == "true":
        return ref
    if mode == "map":
        return tskit.load(cache / f"{seed}-map.trees")
    return intervene(ref, seed, mode, donors)


def repaint(ts, donors):
    tables = ts.dump_tables()
    tables.mutations.clear()
    for tree in ts.trees():
        for site in tree.sites():
            _, muts = tree.map_mutations(
                donors[site.id], ["0", "1"], ancestral_state="0"
            )
            start = len(tables.mutations)
            for m in muts:
                tables.mutations.add_row(
                    site=site.id,
                    node=m.node,
                    derived_state=m.derived_state,
                    parent=-1 if m.parent < 0 else start + m.parent,
                )
    return tables.tree_sequence()


def age_groups(ts):
    # In a binary tree each active internal node contributes two child spans.
    span = np.bincount(
        ts.edges_parent, ts.edges_right - ts.edges_left, minlength=ts.num_nodes
    )
    order = np.argsort(ts.nodes_time)
    age = np.cumsum(span[order])
    return ts.nodes_time[order[np.searchsorted(age, age[-1] / 2)]]


def collapse(ts, remove, donors):
    # Walk removed parents upward, splitting at every incoming edge endpoint.
    # Preserve the local root even when it falls in the removed set.
    length = ts.sequence_length + 1
    key = ts.edges_child * length + ts.edges_left
    order = np.argsort(key)
    starts = np.r_[key[order], np.inf]
    ends = ts.edges_child[order] * length + ts.edges_right[order]
    parents = ts.edges_parent[order]
    keep = ~remove[ts.edges_child]
    batch = [
        a[keep]
        for a in (ts.edges_left, ts.edges_right, ts.edges_parent, ts.edges_child)
    ]
    result = []
    while len(batch[0]):
        left, right, parent, child = batch
        x = parent * length + left
        j = np.searchsorted(starts, x, side="right") - 1
        up = remove[parent] & (j >= 0) & (x < ends[j])
        cut = np.where(up, ends[j], starts[j + 1]) - parent * length
        end = np.where(remove[parent], np.minimum(right, cut), right)
        result.append([a[~up] for a in (left, end, parent, child)])
        rest = end < right
        batch = [
            np.concatenate((a[up], b[rest]))
            for a, b in zip(
                (left, end, parents[j], child), (end, right, parent, child), strict=True
            )
        ]
    tables = ts.dump_tables()
    tables.mutations.clear()
    tables.edges.set_columns(
        **dict(
            zip(
                ["left", "right", "parent", "child"],
                [np.concatenate(col) for col in zip(*result, strict=True)],
                strict=True,
            )
        )
    )
    tables.sort()
    tables.edges.squash()
    tables.sort()
    return repaint(tables.tree_sequence(), donors)


def intervene(ref, seed, mode, donors):
    if mode == "unary":
        full = tskit.load(cache / f"{seed}-full.trees")
        ts = full.simplify(full.samples()[-ref.num_samples :], keep_unary=True)
        return ts.delete_sites(
            np.flatnonzero(~np.isin(ts.sites_position, ref.sites_position))
        )
    if mode == "raw":
        tables = tskit.load(cache / f"{seed}-raw.trees").dump_tables()
        tables.edges.drop_metadata()
        tables.simplify(keep_unary=True)
        return tables.tree_sequence()
    if mode == "pars":
        return repaint(ref, donors)
    recent = ref.nodes_time <= age_groups(ref)
    internal = ref.nodes_time > 0
    if mode in ("recent", "ancient", "random"):
        remove = dict(
            recent=recent,
            ancient=~recent,
            random=np.random.default_rng(seed).random(len(recent)) < 0.5,
        )[mode]
        return collapse(ref, internal & remove, donors)
    return extra(ref, seed, mode, donors)


def fragment(ts, selected, width):
    """Replace selected internal IDs at regular cuts, keeping all local trees."""
    tables = ts.dump_tables()
    # Discard metadata on synthetic copies. Mutation IDs and parents survive.
    tables.nodes.drop_metadata()
    tables.edges.drop_metadata()
    tables.edges.clear()
    new = np.arange(ts.num_nodes, dtype=np.int32)
    mapped = ts.mutations_node.copy()
    pos = ts.sites_position[ts.mutations_site]
    for x in np.arange(0, ts.sequence_length, width):
        stop = min(x + width, ts.sequence_length)
        overlap = (ts.edges_left < stop) & (ts.edges_right > x)
        child = ts.edges_child[overlap]
        parent = ts.edges_parent[overlap]
        if x > 0:
            active = np.unique(parent)
            ids = active[selected[active]]
            new[ids] = len(tables.nodes) + np.arange(len(ids))
            tables.nodes.append_columns(
                flags=ts.nodes_flags[ids], time=ts.nodes_time[ids]
            )
        tables.edges.append_columns(
            left=np.maximum(x, ts.edges_left[overlap]),
            right=np.minimum(stop, ts.edges_right[overlap]),
            parent=new[parent],
            child=new[child],
        )
        sites = (pos >= x) & (pos < stop)
        mapped[sites] = new[ts.mutations_node[sites]]
    tables.mutations.node = mapped
    tables.sort()
    tables.edges.squash()
    tables.sort()
    return tables.tree_sequence()


def extra(ref, seed, mode, donors):
    if mode.startswith("tip-") or mode.startswith("clone-"):
        ts = transform(ref, seed, mode.split("-")[1], donors)
        return pendant(ts, mode.startswith("clone-"))
    if mode in ("bottom", "top"):
        ts = unary_subset(ref, seed, "donor")
        return bottom(ts) if mode == "bottom" else repaint(ts, donors)
    if mode.startswith("extend-"):
        ts = transform(ref, seed, mode.split("-")[1], donors)
        tables = ts.dump_tables()
        tables.compute_mutation_times()
        return tables.tree_sequence().extend_haplotypes()
    if mode.startswith("keep-"):
        return unary_subset(ref, seed, mode.split("-")[1])
    recent = ref.nodes_time <= age_groups(ref)
    internal = ref.nodes_time > 0
    if mode.startswith("split"):
        which = mode.split("-")[1]
        ts = ref
        if which == "map":
            ts = tskit.load(cache / f"{seed}-map.trees")
        selected = ts.nodes_time > 0
        if which == "recent":
            selected &= recent
        if which == "ancient":
            selected &= ~recent
        return fragment(ts, selected, 50000)
    if mode == "silent":
        silent = np.bincount(ref.mutations_node, minlength=ref.num_nodes) == 0
        return collapse(ref, internal & silent, donors)
    raise ValueError(mode)


def unary_subset(ref, seed, subset):
    full = tskit.load(cache / f"{seed}-full.trees")
    samples = full.samples()[-ref.num_samples :]
    _, mapping = full.simplify(samples, map_nodes=True)
    keep = mapping >= 0
    if subset == "young":
        keep &= full.nodes_time <= age_groups(ref)
    if subset == "old":
        keep &= full.nodes_time > age_groups(ref)
    if subset == "target":
        keep = mapping < 0
    tables = full.dump_tables()
    # keep_unary_in_individuals offers an exact per-node subset switch.
    tables.nodes.individual = np.where(keep, 0, -1).astype(np.int32)
    tables.simplify(samples, keep_unary_in_individuals=True)
    ts = tables.tree_sequence()
    return ts.delete_sites(
        np.flatnonzero(~np.isin(ts.sites_position, ref.sites_position))
    )


def pendant(ts, lift=False):
    """Add a persistent copy of each sample's lineage before tip mutations."""
    tables = ts.dump_tables()
    tables.edges.drop_metadata()
    tables.nodes.drop_metadata()
    samples = ts.samples()
    n = len(samples)
    time = np.min(ts.nodes_time[ts.edges_parent]) / 2
    tables.nodes.append_columns(
        flags=np.zeros(n, dtype=np.uint32), time=np.full(n, time)
    )
    child = ts.edges_child.copy()
    child[child < n] += ts.num_nodes
    tables.edges.child = child
    tables.edges.append_columns(
        left=np.zeros(n),
        right=np.full(n, ts.sequence_length),
        parent=samples + ts.num_nodes,
        child=samples,
    )
    tables.mutations.time = np.full(ts.num_mutations, tskit.UNKNOWN_TIME)
    if lift:
        node = ts.mutations_node.copy()
        node[node < n] += ts.num_nodes
        tables.mutations.node = node
    tables.sort()
    return tables.tree_sequence()


def bottom(ts):
    # Push mutations through unary chains to the nearest branching or sample node.
    tables = ts.dump_tables()
    node = ts.mutations_node.copy()
    for tree in ts.trees():
        for mut in tree.mutations():
            u = mut.node
            while tree.num_children(u) == 1:
                u = tree.left_child(u)
            node[mut.id] = u
    tables.mutations.time = np.full(ts.num_mutations, tskit.UNKNOWN_TIME)
    tables.mutations.node = node
    tables.sort()
    return tables.tree_sequence()


def prepare():
    cache.mkdir(parents=True, exist_ok=True)
    for seed in range(801, 805):
        simulate(2048, 2000000, seed)
    for seed in range(701, 713):
        simulate(2048, 250000, seed, growth=seed <= 706)
    for seed in range(401, 405):
        simulate(20000, 100000, seed)
    for seed in range(501, 525):
        simulate(512, 500000, seed, growth=seed < 513, full=True, targets=16)
    for seed in range(601, 625):
        simulate(128, 250000, seed, growth=seed < 613, full=True, targets=24)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--seeds", nargs="+", type=int)
    parser.add_argument("modes", nargs="*")
    args = parser.parse_args()
    if args.seeds is None:
        prepare()
    else:
        run(args.seeds, args.modes)
