"""Export the validated rice pilot to Beagle, preserving alleles and donor phases."""

import argparse
import json
import subprocess
import tomllib
from pathlib import Path

import map_trials
import numpy as np
import zarr


def header(ids, chrom=2):
    length = {2: map_trials.LENGTH, 3: 36_413_819}[chrom]
    names = "\t".join(ids)
    return (
        f"##fileformat=VCFv4.2\n##contig=<ID={chrom},length={length}>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{names}\n"
    ).encode()


def record(pos, alleles, calls, phased, chrom=2):
    ref, alt = alleles
    fields = f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\t.\t.\tGT".encode()
    if phased:
        lookup = np.array([b"\t0|0", b"\t0|1", b"\t1|0", b"\t1|1"])
        code = 2 * calls[:, 0] + calls[:, 1]
    else:
        lookup = np.array([b"\t0/0", b"\t0/1", b"\t1/1"])
        code = calls.sum(axis=1)
    return fields + lookup[code].tobytes() + b"\n"


def prepare(base, job, out, data):
    tune = base / "tuning"
    out.mkdir(exist_ok=True)
    cfg = tomllib.loads((job / "run.toml").read_text())
    panel = json.loads((base / "panel.json").read_text())
    excluded = set(panel["masked"] + panel["paired"])
    assert excluded == set(cfg["source"][0]["samples"].removeprefix("^").split(","))
    store = zarr.open_group(cfg["source"][0]["path"], mode="r")
    ids = list(store["sample_id"][:])
    columns = [i for i, name in enumerate(ids) if name not in excluded]
    assert len(columns) == json.loads((job / "validation.json").read_text())["donors"]
    rows = np.load(job / "site_to_vcz.npy")
    chrom = int(cfg["source"][0]["regions"].split(":")[0])
    length, total_cm = {
        2: (map_trials.LENGTH, map_trials.TOTAL_CM),
        3: (36_413_819, 166.8),
    }[chrom]
    pos = data["pos"]
    alleles = data["alleles"]
    typed = data["typed"]
    queries = data["queries"]
    np.testing.assert_array_equal(pos, store["variant_position"][:][rows])
    np.testing.assert_array_equal(
        alleles, store["variant_allele"][:][rows].astype(object).astype(str)
    )
    assert np.all(queries[:, :, ~typed] == -1)
    assert np.all(np.isin(queries[:, :, typed], [0, 1]))
    for mode in ["phased", "unphased"]:
        with (out / f"{mode}.vcf").open("wb") as stream:
            stream.write(header(panel["masked"], chrom))
            for j in np.flatnonzero(typed):
                stream.write(
                    record(
                        pos[j], alleles[j], queries[:, :, j], mode == "phased", chrom
                    )
                )
    events = tune / "recombination_samples.txt"
    map_trials.check_digest(
        events, "4e496322a4eeafd6c1c17a150415018097f64b9655b84d91326a6ef2ea2c09b7"
    )
    chromosomes, positions = np.loadtxt(
        events, skiprows=1, usecols=(0, 1), dtype=int, unpack=True
    )
    for name in ["uniform", "nam-1", "nam-0.1", "nam-10"]:
        scale = 1 if name == "uniform" else float(name.split("-")[1])
        hapmap = out / f"{name}.hapmap"
        map_trials.write_map(hapmap, positions[chromosomes == chrom], scale, chrom)
        points = np.loadtxt(hapmap, skiprows=1)
        with (out / f"{name}.map").open("w") as stream:
            for i, (_, bp, _, cm) in enumerate(points):
                bp = max(1, int(bp))
                if name == "uniform":
                    cm = bp * total_cm / length
                print(chrom, f"m{i}", cm, bp, file=stream)
    if (out / "donors.bref3").exists():
        return
    map_trials.check_digest(
        Path("work/bref3.jar"),
        "6166426f63b2c1cfed9e2cda2f9ba59ef3b3c19fdfc988a9ec6036358457e3f2",
    )
    tmp = out / "donors.partial"
    cmd = ["java", "-XX:ActiveProcessorCount=6", "-Xmx14g", "-jar", "work/bref3.jar"]
    with (
        tmp.open("wb") as dest,
        subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=dest) as proc,
    ):
        with proc.stdin as stream:
            stream.write(header([ids[i] for i in columns], chrom))
            gt = store["call_genotype"]
            width = gt.chunks[0]
            for start in range(rows[0] // width * width, rows[-1] + 1, width):
                a, b = np.searchsorted(rows, [start, start + width])
                block = gt[start : start + width][:, columns, :]
                selected = block[rows[a:b] - start]
                assert np.all((selected == 0) | (selected == 1))
                for j in range(a, b):
                    stream.write(
                        record(pos[j], alleles[j], selected[j - a], True, chrom)
                    )
                if start % 10000 == 0:
                    print("Reference rows", b, flush=True)
        if proc.wait() != 0:
            raise RuntimeError("bref3 conversion failed")
    tmp.replace(out / "donors.bref3")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base", type=Path)
    base = parser.parse_args().base
    with np.load(base / "tuning/queries.npz") as data:
        prepare(base, base / map_trials.PILOT, base / "tuning/beagle", data)
