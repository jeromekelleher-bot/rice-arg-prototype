"""Measure one process with a shared immutable index, including setup and output."""

import argparse
import hashlib
import json
import resource
import subprocess
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import _tsls
import numpy as np
import tskit
import tsls
from inheritance_panel import arms, base, root, weights


def rss():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss


def report(**fields):
    print(json.dumps(fields), flush=True)


def run(args):
    tic = time.perf_counter()
    cpu = time.process_time()
    arm = args.arm
    folder = base / arm
    path = folder / "result.trees"
    ref = (
        Path("results/rice-arms/trees.sha256").read_text().splitlines()[arms.index(arm)]
    )
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        tree = hashlib.file_digest(stream, "sha256").hexdigest()
    assert ref == f"{tree}  {arm}/result.trees"
    build = Path(_tsls.__file__).resolve()
    rev = subprocess.check_output(
        ["git", "-C", build.parent, "rev-parse", "HEAD"], text=True
    ).strip()
    digest.update(Path(__file__).read_bytes())
    digest.update(tree.encode())
    digest.update(build.read_bytes())
    digest.update(Path(tsls.matching.__file__).read_bytes())
    digest.update(f"conserving-{args.rank}-0.04".encode())
    data = np.load(weights / (arm + ".npz"))
    typed = data["typed"]
    y = data["truth"]
    observed = data["queries"][:, :, typed]
    pos = data["pos"]
    alleles = data["alleles"]
    np.testing.assert_array_equal(observed.sum(axis=1), y[:, typed])
    bp, g = np.loadtxt(
        base / "tuning/beagle" / arm / "nam-1.hapmap", skiprows=1, usecols=(1, 3)
    ).T
    h = np.interp(pos, bp, g) * (3 * 0.04 * 3e6 / 37870)
    rho = -np.expm1(-np.diff(h, prepend=h[0]))
    freq = np.load(weights / arm / "index.npz")
    assert int(freq["n"]) == 37870
    maf = np.diff(freq["offsets"])[~typed] / 37870
    bins = np.searchsorted([0.01, 0.05], maf, side="right")
    for x in [rho, typed, y, observed, alleles, bins]:
        digest.update(x.tobytes())
    for name in ("beagle-dosage.npy", "beagle-phase.npy"):
        with (root / arm / name).open("rb") as stream:
            digest.update(hashlib.file_digest(stream, "sha256").digest())
    key = digest.hexdigest()
    directory = Path("work/dip48") / key
    directory.mkdir(exist_ok=True, parents=True)
    beagle = np.load(root / arm / "beagle-dosage.npy", mmap_mode="r")
    phase = np.load(root / arm / "beagle-phase.npy")
    ts = tskit.load(path)
    assert ts.num_samples == 37870
    np.testing.assert_array_equal(ts.sites_position, pos)
    loaded = time.perf_counter()
    idx = tsls.Index(ts, alleles=alleles)
    ready = time.perf_counter()
    report(
        arm=arm,
        workers=args.workers,
        rank=args.rank,
        revision=rev,
        key=key,
        load=loaded - tic,
        index=ready - loaded,
        sites=len(pos),
        nodes=ts.num_nodes,
        edges=ts.num_edges,
        typed=int(typed.sum()),
        counts=np.bincount(bins, minlength=3).tolist(),
        max_active=int(idx.num_tree_nodes.max()),
        hets=(y[:, typed] == 1).sum(axis=1).tolist(),
        rss=rss(),
    )
    local = threading.local()

    def solve(t):
        result = directory / f"{t}.json"
        if args.resume and result.exists():
            return dict(json.loads(result.read_text()), resumed=True)
        start = time.perf_counter()
        thread = time.thread_time()
        if not hasattr(local, "alg"):
            local.alg = tsls.Diploid(idx, model="conserving")
        calls = np.where(typed, y[t], -1)
        het = y[t, typed] == 1
        same = np.diff(observed[t, 0, het]) == 0
        np.testing.assert_allclose(beagle[t, typed], y[t, typed], atol=0.001)
        before = time.perf_counter()
        p = local.alg.run(calls, rho, 0.04, rank=args.rank)
        end = time.perf_counter()
        np.testing.assert_allclose(
            p.genotype_probabilities.sum(axis=1), 1, atol=1e-10, rtol=0
        )
        assert np.isfinite(p.log_likelihood) and np.isfinite(p.same_phase).all()

        tie = abs(p.same_phase - 0.5) <= 1e-10

        def score(dose, link):
            err = dose[~typed] - y[t, ~typed]
            return {
                "sse": float(err @ err),
                "by_maf": np.bincount(bins, weights=err * err, minlength=3).tolist(),
                "switches": int(((link >= 0.5) != same).sum()),
                "away": int((((link >= 0.5) != same) & ~tie).sum()),
            }

        record = {
            "target": t,
            "hidden": int((~typed).sum()),
            "links": len(same),
            "tsls": score(p.dosage, p.same_phase),
            "beagle": score(beagle[t].astype(float), np.diff(phase[t, het]) == 0),
            "ties": int(tie.sum()),
            "brier": float(np.square(same - p.same_phase).sum()),
            "setup": before - start,
            "inference": end - before,
            "cpu": time.thread_time() - thread,
        }
        tmp = result.with_suffix(".tmp")
        tmp.write_text(json.dumps(record))
        tmp.replace(result)
        return dict(record, wall=time.perf_counter() - start)

    with ThreadPoolExecutor(args.workers) as pool:
        targets = args.targets
        if args.forecast is not None:
            targets = [3, 5, 0, 2] + [t for t in range(50) if t not in (3, 5, 0, 2)]
            forecast = json.loads(args.forecast.read_text())[arm]
            assert forecast["workers"] == args.workers and forecast["rank"] == args.rank
        first = targets[: args.workers]
        for batch in (first, targets[args.workers :]):
            for fut in as_completed([pool.submit(solve, t) for t in batch]):
                report(**fut.result(), elapsed=time.perf_counter() - tic, rss=rss())
            if batch is first and args.forecast is not None:
                seconds = time.perf_counter() - ready
                report(first_batch=seconds, forecast=forecast["batch"], rss=rss())
                if seconds > forecast["upper_batch"] or rss() > forecast["max_kib"]:
                    raise RuntimeError(
                        "Reassess throughput or memory before continuing"
                    )
    report(total=time.perf_counter() - tic, cpu=time.process_time() - cpu, rss=rss())


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("arm", choices=arms)
    parser.add_argument("--rank", type=int, required=True)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--targets", type=int, nargs="+", default=[3, 5])
    parser.add_argument("--resume", action="store_true")
    parser.add_argument(
        "--forecast",
        type=Path,
        help="Run all targets with first-batch checks against this forecast",
    )
    run(parser.parse_args())
