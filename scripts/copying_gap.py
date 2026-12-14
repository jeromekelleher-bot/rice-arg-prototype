"""Mechanism controls for the chr2 pilot. Run from repository root."""

import argparse
import json
from pathlib import Path

import numpy as np
import tskit
import tsls

base = Path("../rice-data/run/dev")
tune = base / "tuning"
out = Path("work/gap")
results = Path("results/pilot-100k/gap")
data = dict(np.load(tune / "queries.npz"))
pos = data["pos"].astype(float)
assert np.all(data["queries"][:, :, ~data["typed"]] == -1)
assert np.isin(data["queries"][:, :, data["typed"]], [0, 1]).all()
bp, cm = np.loadtxt(tune / "nam-1.map", skiprows=1, usecols=(1, 3)).T
# Express map in bp equivalents, preserving total length.
matched = np.interp(pos, bp, cm) * 0.04 * 3000000 / 37870
nam = np.interp(pos, bp, cm)
nam *= np.ptp(pos) / np.ptp(nam)
haps, inverse = np.unique(
    data["queries"].reshape(-1, len(pos)), axis=0, return_inverse=True
)
ts_path = base / "chr2-100000-t12/result.trees"


def run(label, predict):
    path = out / (label + ".npy")
    if not path.exists():
        p = predict()
        assert np.isfinite(p).all() and p.min() > -1e-6 and p.max() < 1.000001
        dosage = p[inverse.ravel()].reshape(data["queries"].shape).sum(axis=1)
        np.save(path, dosage.astype("f4"))
    err = np.load(path) - data["truth"]
    print(label, np.sqrt(np.mean(err[:, ~data["typed"]] ** 2)), flush=True)


def trees(settings):
    ts = tskit.load(ts_path)
    np.testing.assert_array_equal(ts.sites_position, pos)
    idx = tsls.Index(ts, alleles=data["alleles"])
    print(len(haps), np.percentile(idx.num_tree_nodes, [0, 50, 100]), flush=True)
    engine = tsls.AlleleProbabilities(idx, model="tree_nodes")
    for setting in settings:
        name, rate, error = setting.split(",")
        r = -np.expm1(-float(rate) * np.diff({"bp": pos, "nam": nam}[name], prepend=0))

        def predict(r=r, error=error):
            return np.array([engine.run(h, r, float(error))[0][:, 1] for h in haps])

        run("tree-" + setting, predict)


def prepare():
    ts = tskit.load(ts_path)
    np.testing.assert_array_equal(ts.sites_position, pos)
    assert ts.num_samples == 37870
    offsets = [0]
    flip = []
    with (out / "carriers.bin").open("wb") as file:
        for v, pair in zip(ts.variants(), data["alleles"], strict=True):
            assert not v.has_missing_data and set(v.alleles) <= set(pair)
            alt = (
                v.genotypes == v.alleles.index(pair[1])
                if pair[1] in v.alleles
                else np.zeros(ts.num_samples, bool)
            )
            flip.append(alt.sum() > ts.num_samples / 2)
            carriers = np.flatnonzero(alt != flip[-1]).astype(np.int32)
            offsets.append(offsets[-1] + len(carriers))
            file.write(carriers.tobytes())
    np.savez(out / "index.npz", flip=flip, offsets=offsets)
    print(offsets[-1])


def leaf(settings):
    from leaf_ls import posterior

    index = dict(np.load(out / "index.npz"))
    ids = np.memmap(out / "carriers.bin", mode="r", dtype="i4")
    for setting in settings:
        name, rate, error = setting.split(",")
        x = {"bp": pos, "nam": nam}[name] * float(rate)
        run(
            "leaf-" + setting,
            lambda x=x, error=error: posterior(
                37870,
                data["typed"],
                ids,
                **index,
                queries=haps,
                x=x,
                error=float(error),
            ),
        )


def project():
    from leaf_ls import posterior

    index = dict(np.load(out / "index.npz"))
    ids = np.memmap(out / "carriers.bin", mode="r", dtype="i4")
    for label, x, error in [
        ("matched", matched, 0.08),
        ("original", pos * 1e-5, 0.001),
    ]:
        predictions = posterior(
            37870,
            data["typed"],
            ids,
            **index,
            queries=haps,
            x=x,
            error=error,
            approximations=True,
        )
        for method, p in zip(["exact", "linear", "pruned"], predictions):
            run(method + "-" + label, lambda p=p: p)


def score(labels):
    from beagle_trials import dosage

    ids = json.loads((base / "panel.json").read_text())["masked"]
    vcf = tune / "beagle/phased-nam-1-3000000-0.08-1600-0.0005-73.vcf.gz"
    np.save(out / "beagle.npy", dosage(vcf, ids, pos, data["alleles"]))
    for label in labels:
        assert "jar finished" in (out / (label + ".stdout")).read_text()
        pred = dosage(out / (label + ".vcf.gz"), ids, pos, data["alleles"])
        print(
            label,
            np.mean((pred[:, ~data["typed"]] - data["truth"][:, ~data["typed"]]) ** 2)
            ** 0.5,
        )
        np.save(out / (label + ".npy"), pred)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "command", choices=["trees", "leaf", "prepare", "score", "project"]
    )
    parser.add_argument(
        "settings", nargs="*", help="map,rate,error settings or Beagle result names"
    )
    args = parser.parse_args()
    out.mkdir(exist_ok=True, parents=True)
    if args.command == "prepare":
        prepare()
    elif args.command == "project":
        project()
    elif not args.settings:
        parser.error("Provide at least one setting")
    else:
        {"leaf": leaf, "trees": trees, "score": score}[args.command](args.settings)
