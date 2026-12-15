"""Fresh replication with settings selected and committed before generation."""

import csv
import json
from concurrent.futures import ThreadPoolExecutor
from itertools import product

import numpy as np
from an_beagle import densities, hidden, load, native, out, prepare, score, stock
from an_pairs import Kernel, base, designs
from an_sim_report import bootstrap, compare


def settings():
    with (out / "short-training.csv").open() as f:
        stock_params = {
            int(row["typed"]): tuple(json.loads(row["setting"]))
            for row in csv.DictReader(f)
            if row["selected"] == "1"
        }
    with (out / "simulation-settings.csv").open() as f:
        local = {
            (
                row["source"],
                int(row["typed"]),
                row["model"],
                int(row["samples"]),
            ): tuple(float(row[k]) for k in ("global", "local", "mu"))
            for row in csv.DictReader(f)
        }
    return stock_params, local


def replicate(job):
    design, i = job
    path = base / design / str(i) / "fresh.csv"
    if path.exists():
        return
    beagle, local = settings()
    a = load(design, i)
    prepare(a)
    with path.with_suffix(".tmp").open("w") as f:
        w = csv.writer(f, lineterminator="\n")
        for n in densities:

            def save(label, p, n=n):
                w.writerow([n, label, *score(a, n, p)])

            save("beagle", stock(a, n, beagle[n]))
            h = np.where(hidden(a, n), -1, a.y).astype("i1")
            multiplier = 1 if n == 25 else 4
            grid = [(m, multiplier, 0.0005) for m in ("conserving", "tree_nodes")]
            for src, ts in a.trees.items():
                for (m, _, _), p in native(a, n, src, grid):
                    save(src + "_" + m, p)
                    if m == "conserving":
                        save(src + "_rounded", np.round(p, 2))
                solver = Kernel(
                    ts, lambda x: x * 4e-4 / 128, library="work/allnodes/tiles.so"
                )
                for m in ["grand", "hierarchy", "global"]:
                    for samples in (0, 1):
                        if m == "global":
                            if samples == 0 or src == "inferred":
                                continue
                            args = multiplier, 0, 0.0005
                        else:
                            args = local[src, n, m, samples]
                        pred = np.vstack(
                            [
                                solver.run(
                                    batch, m, "global", *args, samples=bool(samples)
                                ).prediction
                                for batch in np.split(h, 6)
                            ]
                        )
                        save(
                            src + "_" + m + ("_samples" if samples else "_all"),
                            pred[::2] + pred[1::2],
                        )
    path.with_suffix(".tmp").replace(path)
    print(design, i, flush=True)


def report():
    table = {}
    with (out / "confirmation-pairs.csv").open("w") as file:
        w = csv.writer(file, lineterminator="\n")
        w.writerow(["design", "replicate", "markers", "method", "calls", "sse"])
        for d, i in product(designs, range(40, 70)):
            with (base / d / str(i) / "fresh.csv").open() as f:
                rows = {}
                for n, label, count, sse in csv.reader(f):
                    rows[int(n), label] = int(count), float(sse)
                    w.writerow([d, i, n, label, count, sse])
                table[d, i] = rows
    with (out / "confirmation.csv").open("w") as file:
        w = csv.writer(file, lineterminator="\n")
        w.writerow(
            [
                "design",
                "markers",
                "model",
                "reference",
                "calls",
                "rmse",
                "reference_rmse",
                "ratio",
                "lower95",
                "upper95",
                "wins",
                "pairs",
            ]
        )
        for group in ("pooled", *designs):
            keys = [key for key in table if group in ("pooled", key[0])]
            boot = bootstrap(len(keys) // 30)
            labels = sorted({label for n, label in table[keys[0]]})
            for count in ("both", *densities):
                ns = densities if count == "both" else (count,)
                data = {
                    m: np.array(
                        [np.sum([table[k][n, m] for n in ns], axis=0) for k in keys]
                    )
                    for m in labels
                }
                contrasts = [(label, "beagle") for label in labels if label != "beagle"]
                contrasts.extend(
                    [
                        ("inferred_conserving", "true_conserving"),
                        ("true_conserving", "true_global_samples"),
                        ("true_conserving", "true_tree_nodes"),
                        ("true_grand_all", "true_grand_samples"),
                        ("true_hierarchy_all", "true_hierarchy_samples"),
                    ]
                )
                for a, b in contrasts:
                    w.writerow([group, count, a, b, *compare(data[a], data[b], boot)])


if __name__ == "__main__":
    with ThreadPoolExecutor(2) as pool:
        list(pool.map(replicate, product(designs, range(40, 70))))
    report()
