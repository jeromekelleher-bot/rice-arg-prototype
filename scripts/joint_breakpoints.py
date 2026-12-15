"""Build raw current-tsinfer matches, retaining switch bounds before simplification."""

import argparse
import csv
from pathlib import Path

import numpy as np
import tskit
import helpers
from tsinfer import breakpoints, config, pipeline

cache = Path("work/joint/breakpoints")


def settings(ref, mode):
    store = helpers.make_sample_vcz(
        genotypes=ref.genotype_matrix()[:, :, None],
        positions=ref.sites_position,
        alleles=np.tile(["0", "1"], (ref.num_sites, 1)),
        ancestral_state=np.full(ref.num_sites, "0"),
        sequence_length=int(ref.sequence_length),
    )
    ac = ref.genotype_matrix().sum(axis=1)
    distance = np.median(np.diff(ref.sites_position[ac > 1])) * 1e-8
    mismatch = -np.expm1(-2 * distance) / 2
    params = dict(mismatch=mismatch, recombination_rate=1e-8)
    if mode == "low":
        params["mismatch"] *= 0.1
    if mode == "high":
        params["mismatch"] *= 10
    if mode == "flat":
        params = dict(mismatch=mismatch, recombination=mismatch)
    return config.Config(
        sources={
            "ref": config.Source(path=store, name="ref"),
            "anc": config.Source(path=None, name="anc", sample_time="sample_time"),
        },
        ancestors=[config.AncestorsConfig(name="anc", path=None, sources=["ref"])],
        match=config.MatchConfig(
            sources={
                "anc": config.MatchSourceConfig(
                    node_flags=0, create_individuals=False, **params
                ),
                "ref": config.MatchSourceConfig(**params),
            },
            path_compression=mode == "pc",
            output="unused.trees",
        ),
        ancestral_state=config.AncestralState(
            path=store, field="variant_ancestral_allele"
        ),
    )


def build(seed, mode):
    ref = tskit.load(cache / f"input-{seed}.trees")
    source = "map" if mode in ("root", "pars", "rootpars") else mode
    source, _, strategy = source.partition("-")
    cfg = settings(ref, source)
    path = cache / f"raw-{seed}-{source}.trees"
    if not path.exists():
        ts = pipeline.run(cfg, num_threads=1)
        ts.dump(path)
    ts = tskit.load(path)
    bounds = ts.tables.edges.metadata.view("<i4").reshape(-1, 2)
    raw = ts
    if strategy:
        extend = source == "map" and strategy != "ties"
        ts = breakpoints.resolve_breakpoints(
            raw, strategy="shared" if strategy == "ties" else strategy, extend=extend
        )
    before = np.lexsort((raw.edges_left, raw.edges_child))
    after = np.lexsort((ts.edges_left, ts.edges_child))
    np.testing.assert_array_equal(ts.edges_parent[after], raw.edges_parent[before])
    old = raw.edges_left[before]
    new = ts.edges_left[after]
    switches = (
        (raw.edges_child[before][1:] == raw.edges_child[before][:-1])
        & (raw.edges_parent[before][1:] != raw.edges_parent[before][:-1])
        & (raw.edges_right[before][:-1] == old[1:])
    )
    moved = new != old
    changes = np.count_nonzero(moved)
    intervals = bounds[before]
    outside = np.count_nonzero((new < intervals[:, 0]) | (new > intervals[:, 1]))
    if source == "flat" or strategy == "ties":
        assert outside == 0
    print(seed, mode, changes, outside, flush=True)
    cfg.post_process = config.PostProcessConfig(
        split_ultimate=mode not in ("root", "rootpars")
    )
    cfg.augment_sites = config.AugmentSitesConfig(sources=["ref"])
    final = pipeline.augment_sites(pipeline.post_process(ts, cfg), cfg)
    if mode in ("pars", "rootpars"):
        donors = final.genotype_matrix()
        tables = final.dump_tables()
        tables.mutations.clear()
        for tree in final.trees():
            for site in tree.sites():
                j = site.id
                ancestral, mutations = tree.map_mutations(
                    donors[j], ["0", "1"], ancestral_state="0"
                )
                assert ancestral == "0"
                start = len(tables.mutations)
                for mut in mutations:
                    parent = -1 if mut.parent == -1 else start + mut.parent
                    tables.mutations.add_row(
                        site=j,
                        node=mut.node,
                        derived_state=mut.derived_state,
                        parent=parent,
                    )
        final = tables.tree_sequence()
    print(final.num_trees, final.num_sites, ref.num_sites, ts.metadata, flush=True)
    idx = np.searchsorted(ref.sites_position, final.sites_position)
    np.testing.assert_array_equal(ref.sites_position[idx], final.sites_position)
    np.testing.assert_array_equal(ref.genotype_matrix()[idx], final.genotype_matrix())
    final.dump(cache / f"{seed}-{mode}.trees")
    return [
        seed,
        mode,
        raw.num_trees,
        ts.num_trees,
        switches.sum(),
        np.sum(bounds[:, 0] != bounds[:, 1]),
        changes,
        outside,
        len(np.unique(old[1:][switches])),
        len(np.unique(new[1:][switches])),
    ]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("modes", nargs="+")
    parser.add_argument("--seeds", type=int, nargs="+", default=range(201, 207))
    parser.add_argument("--output")
    parser.add_argument("--donors", type=int, choices=[128, 2048], default=128)
    args = parser.parse_args()
    if args.donors == 2048:
        cache = cache / "large"
    rows = [build(seed, mode) for seed in args.seeds for mode in args.modes]
    if args.output is None:
        raise SystemExit
    with Path(f"diploid/results/joint/{args.output}.csv").open("w") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(
            "seed mode raw_trees resolved_trees switches nontrivial moved outside before_unique after_unique".split()
        )
        writer.writerows(rows)
