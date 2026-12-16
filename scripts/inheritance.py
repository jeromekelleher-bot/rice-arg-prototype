"""Small-panel conserving diploid oracle and time-free terminal sharing weights."""

import itertools
import numpy as np


def sharing(x):
    """Mean inherited fraction for Exp(1) attachment time and edge length x."""
    x = np.asarray(x, dtype=float)
    return 1 + np.divide(np.expm1(-x), x, out=np.full_like(x, -1), where=x > 0)


def edge_probability(prior, counts, exposure, strength=2):
    """Use relative mutation density. Exclude the focal mutation from the count."""
    if prior == 1 or prior == 0:
        return np.full_like(exposure, prior, dtype=float)
    lo, hi = 0.0, 1 / (1 - prior)
    for _ in range(60):
        mid = (lo + hi) / 2
        if sharing(mid) < prior:
            lo = mid
        else:
            hi = mid
    return sharing(mid * (strength + counts - 1) / (strength + exposure))


def kernel(ts, alleles, prob):
    """Return allele-1 probabilities for all nodes, and active donor masks."""
    q = np.zeros((ts.num_sites, ts.num_nodes))
    active = np.zeros_like(q, dtype=bool)
    for tree in ts.trees():
        for site in tree.sites():
            j = site.id
            mutations = {m.node: m.derived_state for m in site.mutations}
            for u in tree.nodes():
                parent = tree.parent(u)
                if parent == -1 and tree.num_children(u) == 0:
                    continue
                active[j, u] = True
                a = (
                    q[j, parent]
                    if parent != -1
                    else float(site.ancestral_state == alleles[j, 1])
                )
                q[j, u] = a
                if u in mutations:
                    b = float(mutations[u] == alleles[j, 1])
                    if parent != -1 and tree.is_sample(u) and not tree.num_children(u):
                        b = a + (b - a) * prob[j]
                    q[j, u] = b
    return q, active


def exact(ts, alleles, calls, rho, mu, prob):
    """Enumerate phase orientations with two independent exact haploid passes."""
    q, active = kernel(ts, alleles, prob)
    n = ts.num_nodes
    het = np.flatnonzero(calls == 1)
    gp = np.zeros((len(calls), 3))
    links = np.zeros(max(0, len(het) - 1))
    # Continuity is lost even for absences in trees without markers.
    continuous = active.copy()
    last = -1
    for t in ts.trees():
        present = np.zeros(n, bool)
        for u in t.nodes():
            present[u] = t.parent(u) != -1 or t.num_children(u) > 0
        if last >= 0 and last + 1 < len(calls):
            continuous[last + 1] &= present
        for site in t.sites():
            last = site.id
            if last + 1 < len(calls):
                continuous[last + 1] &= present
    total = 0.0
    for bits in itertools.product((0, 1), repeat=len(het)):
        h = calls // 2
        h[het] = bits
        weight = 1.0
        predictions = []
        for path in (h, np.where(calls == -1, -1, calls - h)):
            p = mu + (1 - 2 * mu) * q
            obs = np.where(
                path[:, None] < 0, 1 - mu, np.where(path[:, None] == 1, p, 1 - p)
            )
            f = np.zeros_like(q)
            b = np.ones(n)
            posterior = np.zeros(len(q))
            for j in range(len(q)):
                carry = 0 if j == 0 else f[j - 1] * continuous[j] * (1 - rho[j])
                f[j] = (
                    carry + (1 - np.sum(carry)) * active[j] / active[j].sum()
                ) * obs[j]
                z = f[j].sum()
                weight *= z
                f[j] /= z
            for j in reversed(range(len(q))):
                posterior[j] = (f[j] * b) @ q[j] / (f[j] @ b)
                v = b * obs[j]
                avg = v @ active[j] / active[j].sum()
                b = avg + (1 - rho[j]) * continuous[j] * (v - avg)
            predictions.append(posterior)
        a, b = predictions
        gp += weight * np.column_stack(
            ((1 - a) * (1 - b), a * (1 - b) + (1 - a) * b, a * b)
        )
        links += weight * (np.diff(bits) == 0)
        total += weight
    gp /= total
    gp[calls >= 0] = np.eye(3)[calls[calls >= 0]]
    return gp, links / total, np.log(total)
