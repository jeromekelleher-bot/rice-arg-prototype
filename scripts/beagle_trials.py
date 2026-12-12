"""Tune Beagle 5.5 on the same phased and unphased rice pilot markers."""

import argparse
import concurrent.futures
import csv
import dataclasses
import gzip
import itertools
import json
import subprocess
from pathlib import Path

import map_trials
import numpy as np
import score_maps


@dataclasses.dataclass(frozen=True)
class Setting:
    mode: str
    genetic_map: str = "fallback"
    ne: int | None = None
    err: float | None = None
    states: int = 1600
    cluster: float = 0.005
    seed: int = 73

    def name(self):
        if self == Setting(self.mode):
            return f"{self.mode}-default"
        return f"{self.mode}-{self.genetic_map}-{self.ne}-{self.err}-{self.states}-{self.cluster}-{self.seed}"

    def arguments(self, root):
        args = [f"seed={self.seed}", "nthreads=4"]
        if self.genetic_map != "fallback":
            args.append(f"map={root / self.genetic_map}.map")
        if self.ne is not None:
            args.extend(["em=false", f"ne={self.ne}"])
        if self.err is not None:
            args.append(f"err={self.err}")
        if self.states != 1600:
            args.append(f"imp-states={self.states}")
        if self.cluster != 0.005:
            args.append(f"cluster={self.cluster}")
        return args


def dosage(path, ids, positions, alleles, chrom=2):
    result = np.empty((len(positions), len(ids)), dtype=float)
    with gzip.open(path, "rt") as f:
        header = next(line for line in f if line.startswith("#CHROM"))
        assert header.split()[9:] == ids
        for i, (line, pos, pair) in enumerate(zip(f, positions, alleles, strict=True)):
            fields = line.split()
            assert fields[0] == str(chrom) and int(fields[1]) == pos
            assert fields[3:5] == list(pair)
            k = fields[8].split(":").index("DS")
            result[i] = [float(v.split(":")[k]) for v in fields[9:]]
    assert np.all((result >= 0) & (result <= 2))
    return result.T


def screen(mode):
    settings = [Setting(mode)]
    for name in ["fallback", "uniform", "nam-1", "nam-0.1", "nam-10"]:
        if mode == "unphased" and name != "fallback":
            settings.append(Setting(mode, name))
        for ne in [1000, 10000, 100000, 1000000, 10000000]:
            if mode == "phased" and name == "fallback" and ne == 100000:
                continue
            settings.append(Setting(mode, name, ne))
    return settings


def refine(best):
    fixed = best.ne is not None or best.mode == "phased"
    errors = [None, 0.0001, 0.001, 0.01] if fixed else [None]
    return [
        dataclasses.replace(best, err=err, cluster=cluster, states=states)
        for err in errors
        for cluster in [0.005, 0.0005, 0.0]
        for states in [1600, 4800]
    ]


def higher_errors():
    # The first phased NAM optimum hit the upper mismatch boundary.
    for mode in ["phased", "unphased"]:
        for ne in [300000, 1000000, 3000000]:
            for err in [0.02, 0.04, 0.08]:
                yield Setting(mode, "nam-1", ne, err, 1600, 0.0005)
        for ne in [3000000, 10000000]:
            for err in [0.08, 0.12, 0.2]:
                if ne != 3000000 or err != 0.08:
                    yield Setting(mode, "nam-1", ne, err, 1600, 0.0005)


def run_trial(root, setting, data, ids, chrom=2, heap=12):
    prefix = root / setting.name()
    stats = Path(f"{prefix}.json")
    if stats.is_file():
        return json.loads(stats.read_text())
    path = Path(f"{prefix}.vcf.gz")
    if not path.exists():
        cmd = [
            "/usr/bin/time",
            "-v",
            "-o",
            f"{prefix}.time",
            "java",
            "-XX:ActiveProcessorCount=4",
            f"-Xmx{heap}g",
            "-jar",
            "work/beagle.jar",
            f"ref={root}/donors.bref3",
            f"gt={root}/{setting.mode}.vcf",
            f"out={prefix}",
            *setting.arguments(root),
        ]
        with Path(f"{prefix}.stdout").open("w") as log:
            subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=True)
    predicted = dosage(path, ids, data["pos"], data["alleles"], chrom)
    np.testing.assert_array_equal(
        predicted[:, data["typed"]], data["truth"][:, data["typed"]]
    )
    row = score_maps.metrics(data["truth"], predicted, data["typed"])
    row.update(dataclasses.asdict(setting))
    row["label"] = setting.name()
    stats.write_text(json.dumps(row, indent=2))
    print(setting.name(), row["dosage_rmse"], row["variable_rmse"], flush=True)
    return row


def tune(base, workers):
    root = base / "tuning/beagle"
    map_trials.check_digest(
        Path("work/beagle.jar"),
        "7319f4af9638be05c18dcc1bfb8fb41a58a09293507ebf0d54617d0e40df5a70",
    )
    ids = json.loads((base / "panel.json").read_text())["masked"]
    with np.load(base / "tuning/queries.npz") as inputs:
        data = dict(inputs)
    results = {}

    def evaluate(settings):
        with concurrent.futures.ThreadPoolExecutor(workers) as pool:
            tasks = {
                pool.submit(run_trial, root, s, data, ids): s
                for s in dict.fromkeys(settings)
                if s not in results
            }
            for task in concurrent.futures.as_completed(tasks):
                setting = tasks[task]
                results[setting] = task.result()
                rows = sorted(
                    results.values(),
                    key=lambda r: (r["mode"], r["dosage_rmse"], r["label"]),
                )
                tmp = root / "ranking.tmp"
                with tmp.open("w") as f:
                    writer = csv.DictWriter(f, fieldnames=rows[0].keys())
                    writer.writeheader()
                    writer.writerows(rows)
                tmp.replace(root / "ranking.csv")

    modes = ["phased", "unphased"]
    evaluate(
        s
        for pair in itertools.zip_longest(*(screen(m) for m in modes))
        for s in pair
        if s is not None
    )

    def leaders(mode):
        candidates = [s for s in results if s.mode == mode and s.seed == 73]
        return sorted(candidates, key=lambda s: (results[s]["dosage_rmse"], s.name()))

    second = []
    for mode in modes:
        top = leaders(mode)
        second.extend(refine(top[0]))
        other = next(
            s for s in top if s.ne is not None and s.genetic_map != top[0].genetic_map
        )
        second.extend(refine(other))
    evaluate(second)
    evaluate(higher_errors())
    selected = {mode: leaders(mode)[0] for mode in modes}
    evaluate(
        dataclasses.replace(s, seed=seed)
        for mode in modes
        for s in [Setting(mode), selected[mode]]
        for seed in [74, 75]
    )
    summary = {}
    for mode in modes:
        summary[mode] = {}
        for label, s in [("default", Setting(mode)), ("selected", selected[mode])]:
            repeats = [
                results[dataclasses.replace(s, seed=seed)] for seed in [73, 74, 75]
            ]
            summary[mode][label] = {
                "settings": dataclasses.asdict(s),
                "rmse": [r["dosage_rmse"] for r in repeats],
                "variable_rmse": [r["variable_rmse"] for r in repeats],
            }
    (root / "summary.json").write_text(json.dumps(summary, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base", type=Path)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    tune(args.base.resolve(), args.workers)
