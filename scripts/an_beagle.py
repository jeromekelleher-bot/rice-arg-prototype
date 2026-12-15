"""Stock Beagle and native upstream tsls on identical phased simulations."""

import csv
import gzip
import itertools
import json
import subprocess
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import tskit
import tsls
from an_pairs import base

out = Path("results/allnodes")
jar = Path("work/beagle.jar")
densities = (25, 100)
rates = (0.25, 1, 4, 16)
errors = (0.0005, 0.002, 0.01, 0.04)
native_grid = list(itertools.product(("tree_nodes", "conserving"), rates, errors))
stock_grid = [("default",), ("ne", 10000)] + [
    ("manual", g, e, c) for g, e, c in itertools.product(rates, errors, (0.005, 0.0005))
]


@dataclass
class Panel:
    directory: Path
    trees: dict
    y: np.ndarray
    markers: np.ndarray
    positions: np.ndarray


def load(design, i):
    path = base / design / str(i)
    data = np.load(path / "queries.npz")
    trees = {src: tskit.load(path / f"{src}.trees") for src in ("true", "inferred")}
    pos = trees["true"].sites_position
    assert np.all(pos == pos.astype(int))
    return Panel(path, trees, data["truth"], data["markers"], pos.astype(int) + 1)


def write_vcf(path, prefix, positions, haplotypes, sites):
    assert set(np.unique(haplotypes)) <= {0, 1}
    ids = [f"{prefix}{i}" for i in range(len(haplotypes) // 2)]
    g = np.array(["0|0", "0|1", "1|0", "1|1"])[2 * haplotypes[::2] + haplotypes[1::2]]
    with path.open("w") as file:
        print("##fileformat=VCFv4.2", file=file)
        print("##contig=<ID=1,length=250000>", file=file)
        print('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">', file=file)
        print(
            "#CHROM",
            "POS",
            "ID",
            "REF",
            "ALT",
            "QUAL",
            "FILTER",
            "INFO",
            "FORMAT",
            *ids,
            sep="\t",
            file=file,
        )
        for j in sites:
            print(
                1,
                positions[j],
                f"s{j}",
                "A",
                "C",
                ".",
                "PASS",
                ".",
                "GT",
                *g[:, j],
                sep="\t",
                file=file,
            )


def prepare(a):
    folder = a.directory / "beagle"
    folder.mkdir(exist_ok=True)
    ref = a.trees["true"].genotype_matrix().T
    np.testing.assert_array_equal(ref, a.trees["inferred"].genotype_matrix().T)
    write_vcf(folder / "ref.vcf", "R", a.positions, ref, range(len(a.positions)))
    for n in densities:
        write_vcf(folder / f"gt{n}.vcf", "Q", a.positions, a.y, np.sort(a.markers[:n]))
    (folder / "true.map").write_text("1 . 0.000000 1\n1 . 0.249999 250000\n")
    return folder


def read_predictions(path, a, n):
    pred = np.full((12, len(a.positions)), np.nan)
    with gzip.open(path, "rt") as file:
        i = 0
        for line in file:
            if line.startswith("##"):
                continue
            fields = line.strip().split("\t")
            if line.startswith("#CHROM"):
                assert fields[9:] == [f"Q{j}" for j in range(12)]
                continue
            assert int(fields[1]) == a.positions[i] and fields[3:5] == ["A", "C"]
            ds = fields[8].split(":").index("DS")
            pred[:, i] = [float(x.split(":")[ds]) for x in fields[9:]]
            i += 1
    assert i == len(a.positions) and pred.min() >= 0 and pred.max() <= 2
    sites = a.markers[:n]
    np.testing.assert_allclose(
        pred[:, sites], (a.y[::2] + a.y[1::2])[:, sites], atol=0.001
    )
    return pred


def stock(a, n, setting):
    directory = a.directory / "beagle"
    job = directory / ("-".join(map(str, (n, *setting))))
    target = Path(str(job) + ".npz")
    if target.exists():
        return np.load(target)["dosage"]
    cmd = [
        "java",
        "-XX:ActiveProcessorCount=1",
        "-XX:TieredStopAtLevel=1",
        "-Xmx512m",
        "-jar",
        str(jar),
        f"ref={directory}/ref.vcf",
        f"gt={directory}/gt{n}.vcf",
        f"map={directory}/true.map",
        f"out={job}",
        "nthreads=1",
        "seed=73",
    ]
    if setting[0] == "ne":
        cmd.extend(["em=false", f"ne={setting[1]}"])
    elif setting[0] == "manual":
        _, g, mu, c, *search = setting
        cmd.extend(["em=false", f"ne={g * 10000:g}", f"err={mu}", f"cluster={c}"])
        if search:
            step, segment = search
            cmd.extend([f"imp-step={step}", f"imp-segment={segment}"])
    proc = subprocess.run(cmd, check=False, capture_output=True, text=True)
    if proc.returncode:
        raise RuntimeError(proc.stdout + proc.stderr)
    pred = read_predictions(Path(str(job) + ".vcf.gz"), a, n)
    tmp = target.with_suffix(".tmp.npz")
    np.savez(tmp, dosage=pred)
    tmp.replace(target)
    return pred


def hidden(a, n):
    mask = np.ones(len(a.positions), bool)
    mask[a.markers[:n]] = False
    return mask


def native(a, n, src, settings):
    tree = a.trees[src]
    idx = tsls.Index(tree, alleles=[("0", "1")] * tree.num_sites)
    engines = {
        m: tsls.AlleleProbabilities(idx, model=m)
        for m in ("tree_nodes", "conserving", "all_nodes")
    }
    x = a.positions * (4e-4 / 128)
    query = np.where(hidden(a, n), -1, a.y).astype("i1")
    for setting in settings:
        model, g, mu = setting
        r = -np.expm1(-g * np.diff(x, prepend=x[0]))
        pred = np.stack([engines[model].run(h, r, mu)[0][:, 1].copy() for h in query])
        if model == "tree_nodes":
            alt = tsls.recombination_probability(
                tsls.switch_odds(r, idx.num_tree_nodes), tree.num_nodes
            )
            p = engines["all_nodes"].run(query[0], alt, mu)[0][:, 1]
            np.testing.assert_allclose(pred[0], p, atol=1e-9, rtol=0)
        yield setting, pred[::2] + pred[1::2]


def score(a, n, p):
    mask = hidden(a, n)
    error = (p - a.y[::2] - a.y[1::2])[:, mask]
    return error.size, float(np.sum(error**2))


def train(design, i, method):
    a = load(design, i)
    path = a.directory / (method + "-settings.csv")
    if path.exists():
        return
    if method == "beagle":
        prepare(a)
    with path.with_suffix(".tmp").open("w") as file:
        w = csv.writer(file, lineterminator="\n")
        for n in densities:
            if method == "beagle":
                for s in stock_grid:
                    w.writerow([n, method, json.dumps(s), *score(a, n, stock(a, n, s))])
            else:
                for src in a.trees:
                    for s, p in native(a, n, src, native_grid):
                        w.writerow([n, src, json.dumps(s), *score(a, n, p)])
    path.with_suffix(".tmp").replace(path)
    print("train", design, i, method, flush=True)
