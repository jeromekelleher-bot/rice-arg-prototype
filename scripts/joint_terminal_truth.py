"""Measure the donor pendant branch and the target's attachment on that branch."""

import sys
import numpy as np
import tskit
from joint_terminal import cache, out


def trace(ref, full, sites, carriers):
    # The donor lineage is terminal until it first meets another donor,
    # even if a held-out homolog coalesces with it earlier in the full tree.
    count = full.num_samples - ref.num_samples
    x = ref.sites_position[sites]
    indices = np.searchsorted(full.sites_position, x)
    np.testing.assert_array_equal(full.sites_position[indices], x)
    unique = np.bincount(full.mutations_site, minlength=full.num_sites)[indices] == 1
    tree = full.first()
    donor = ref.first()
    length = np.empty(len(sites))
    age = np.empty(len(sites))
    times = np.empty((count, len(sites)))
    for k, (j, u) in enumerate(zip(indices, carriers, strict=True)):
        tree.seek(x[k])
        donor.seek(x[k])
        length[k] = ref.nodes_time[donor.parent(u)]
        age[k] = full.site(j).mutations[0].time
        for v in range(count):
            times[v, k] = full.nodes_time[tree.mrca(v, int(u) + count)]
    assert np.all(age[unique] < length[unique])
    return dict(unique=unique, length=length, age=age, times=times)


def audit(seed):
    ref = tskit.load(cache / f"{seed}-true.trees")
    full = tskit.load(cache / f"{seed}-full.trees")
    ts = tskit.load(cache / f"{seed}-map.trees")
    g = ref.genotype_matrix()
    sites = np.flatnonzero(g.sum(axis=1) == 1)
    carriers = np.argmax(g[sites], axis=1)
    data = trace(ref, full, sites, carriers)
    unique = data["unique"]
    targets = np.load(cache / f"{seed}.npy").reshape(-1, ref.num_sites)
    observed = targets[:, sites]
    np.testing.assert_array_equal(
        observed[:, unique], (data["times"] < data["age"])[:, unique]
    )
    for name, panel in [("map", ts), ("true", ref)]:
        hit = np.zeros(panel.num_sites, bool)
        hit[panel.mutations_site] = panel.mutations_node < ref.num_samples
        counts = np.bincount(panel.mutations_site, minlength=ref.num_sites)
        clean = hit[sites] & (counts[sites] == 1)
        data[name] = clean
    np.savez(out / f"{seed}-audit.npz", sites=sites, carriers=carriers, **data)
    print(seed, len(sites), unique.sum(), data["map"].sum(), flush=True)


if __name__ == "__main__":
    for seed in sys.argv[1:]:
        audit(seed)
