"""Plan from concurrent arm trials or validate a completed cohort."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from inheritance_panel import arms

out = Path("results/dip48")
cache = Path("work/dip48")
trials = ["trialchr2-left-t24", "trial2r", "trialchr3-left-t34", "trial3r"]


def read(name):
    return [
        json.loads(line) for line in (cache / f"{name}.log").read_text().splitlines()
    ]


def total(all_rows, t, key, denom):
    return np.sum(
        [
            [r["tsls"][key], r["beagle"][key], r[denom]]
            for r in all_rows
            if r["target"] == t
        ],
        axis=0,
    )


def cost(times, hets, field):
    typical = [v for t, v in times.items() if t != 3]
    # Fit a two-point cost curve capped at the stress case, then
    # charge the trial's measured scheduling and contention overhead.
    h = np.array(hets)
    low = np.mean([h[v["target"]] for v in typical])
    normal = np.mean([v[field] for v in typical])
    stress = max(normal, times[3][field])
    return np.interp(h, [low, h[3]], [normal, stress])


def forecast():
    estimates = {}
    for arm, name in zip(arms, trials):
        data = read(name)
        setup = data[0]
        assert setup["arm"] == arm and setup["rank"] == 2
        n = setup["workers"]
        assert len(data) == n + 2 and len(setup["hets"]) == 50
        (out / f"{arm}-trial.json").write_text(json.dumps(data, indent=2) + "\n")
        times = {row["target"]: row for row in data[1:-1]}
        batch = data[-1]["total"] - setup["load"] - setup["index"]
        elapsed = cost(times, setup["hets"], "wall")
        overhead = batch / max(row["wall"] for row in times.values())
        # Keep the first group together, then greedily dispatch the rest.
        finish = np.full(n, batch)
        for t in range(50):
            if t not in times:
                finish[np.argmin(finish)] += elapsed[t] * overhead
        init = setup["load"] + setup["index"]
        init_cpu = data[-1]["cpu"] - sum(v["cpu"] for v in times.values())
        estimates[arm] = {
            "workers": n,
            "rank": 2,
            "setup": init,
            "batch": batch,
            "upper_batch": 1.3 * batch,
            "measured_kib": data[-1]["rss"],
            "max_kib": min(13 * 1024**2, int(1.2 * data[-1]["rss"])),
            "seconds": init + finish.max(),
            "upper_seconds": init * 1.3 + np.ceil(50 / n) * 1.3 * batch,
            "cpu": init_cpu + cost(times, setup["hets"], "cpu").sum(),
            "upper_cpu": 1.3 * (init_cpu + 50 * max(r["cpu"] for r in times.values())),
        }
    (out / "forecast.json").write_text(json.dumps(estimates, indent=2) + "\n")
    for key in ["seconds", "upper_seconds", "cpu", "upper_cpu"]:
        print(key, sum(r[key] for r in estimates.values()) / 3600)


def validate():
    all_rows = []
    timings = []
    for arm in arms:
        data = read("cohort-" + arm)
        start = data[0]
        assert start["arm"] == arm and start["rank"] == 2
        rows = [r for r in data if "target" in r]
        assert sorted(r["target"] for r in rows) == list(range(50))
        for r in rows:
            assert r["hidden"] == sum(start["counts"])
            assert r["links"] == max(0, start["hets"][r["target"]] - 1)
            for method in ["tsls", "beagle"]:
                np.testing.assert_allclose(
                    sum(r[method]["by_maf"]), r[method]["sse"], rtol=1e-8
                )
            all_rows.append(dict(r, arm=arm, counts=start["counts"]))
        check = next(r for r in data if "first_batch" in r)
        timings.append([start, check, data[-1]])
    assert len(all_rows) == 200
    assert sum(r["hidden"] for r in all_rows) == 252855800
    assert sum(r["links"] for r in all_rows) == 40848
    (out / "timings.json").write_text(json.dumps(timings, indent=2) + "\n")
    with (out / "cohort.csv").open("w") as stream:
        w = csv.writer(stream, lineterminator="\n")
        w.writerow(
            [
                "group",
                "targets",
                "hidden",
                "links",
                "ties",
                "method",
                "rmse",
                "switches",
                "away",
                "brier",
                "rare",
                "low",
                "common",
            ]
        )
        for group in ["all", "without3", "high", "low", *arms]:
            rows = [
                r
                for r in all_rows
                if group in ("all", r["arm"])
                or (group == "without3" and r["target"] != 3)
                or group == ("high" if r["links"] >= 99 else "low")
            ]
            hidden = sum(r["hidden"] for r in rows)
            links = sum(r["links"] for r in rows)
            counts = np.sum([r["counts"] for r in rows], axis=0)
            for method in ["tsls", "beagle"]:
                v = [r[method] for r in rows]
                rmse = np.sqrt(sum(r["sse"] for r in v) / hidden)
                bins = np.sqrt(np.sum([r["by_maf"] for r in v], axis=0) / counts)
                w.writerow(
                    [
                        group,
                        len(rows),
                        hidden,
                        links,
                        sum(r["ties"] for r in rows),
                        method,
                        rmse,
                        sum(r["switches"] for r in v),
                        sum(r["away"] for r in v),
                        sum(r["brier"] for r in rows) / links
                        if method == "tsls"
                        else "",
                        *bins,
                    ]
                )
    paired = []
    rng = np.random.default_rng(8143)
    for skip in [False, True]:
        targets = [t for t in range(50) if not skip or t != 3]
        counts = rng.multinomial(
            len(targets), [1 / len(targets)] * len(targets), size=10000
        )
        for key, denom in [("sse", "hidden"), ("switches", "links")]:
            summed = counts @ np.array(
                [total(all_rows, t, key, denom) for t in targets]
            )
            rates = summed[:, :2] / summed[:, 2:]
            if key == "sse":
                rates = np.sqrt(rates)
            paired.append(
                [
                    skip,
                    "rmse" if key == "sse" else "switch_rate",
                    *np.quantile(rates[:, 0] - rates[:, 1], [0.025, 0.975]),
                ]
            )
    with (out / "accessions.csv").open("w") as stream:
        w = csv.writer(stream, lineterminator="\n")
        w.writerow(["exclude3", "stat", "lo", "hi"])
        w.writerows(paired)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("stage", choices=["forecast", "validate"])
    if parser.parse_args().stage == "forecast":
        forecast()
    else:
        validate()
