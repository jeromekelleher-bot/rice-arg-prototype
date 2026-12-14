# Reproduce the sample path experiments

Use the [same rice checkout and data](../lineage/REPRODUCE.md) and the existing VM environment with tsinfer 0.5.2.dev364 and tsls 0.1.0a2. Inputs include matched.trees before post-processing on each arm for both inference settings, the pilot ancestor-only checkpoint and its final sample-group physical map, and the original chr2.vcz containing phased WGS. The cache contains individual genotypes, inferred paths and local labels. Keep it private. Begin with an empty work/paths when changing inputs or code.

```bash
export OPENBLAS_NUM_THREADS=1
mkdir -p work/paths results/paths
g++ -std=c++17 -O3 -march=native -shared -fPIC scripts/path_groups.cpp -o work/paths/groups.so
g++ -std=c++17 -O3 -march=native -shared -fPIC scripts/ancestor_path.cpp -o work/paths/path.so
rice_python() {
    uv run --no-project --python work/a2/bin/python --with scipy==1.18.1 python "$@"
}
rice_python scripts/path_groups.py
for arm in chr2-100000-t12 chr2-left-t24 chr2-right-t40 chr3-left-t34 chr3-right-t30
do
    for setting in default uniform
    do
        rice_python scripts/path_events.py "$arm" "$setting"
    done
done
rice_python scripts/path_targets.py
rice_python scripts/ancestor_path.py
WORKERS=4 bash scripts/path_sweep.sh stock fast slow local uniform matched split seeded
rice_python scripts/path_summary.py
rice_python scripts/path_ties.py
rice_python -m pytest -q
```

The Viterbi experiment runs on the 100K pilot. It uses a pilot-specific C++ index with 22-bit node IDs, a single ancestral root (node 0), breakpoints at inference sites, a single binary mutation per site and groups up to 512 nodes. It stops if one query exceeds 50 million traceback links. The stock runs use the installed tsls Viterbi engine. The local and uniform controls use the new decoder. The matcher calls tsinfer's actual sample-group extension for all methods. It keeps the original inferred donor ancestors fixed. It does not rerun earlier ancestor construction or introduce a public library option.

The profile of population consistency on the full arms uses the existing raw sample paths. The two saved settings are the original tsinfer defaults and the previously fitted uniform physical recombination map. Both use a negligible mismatch probability. For these existing samples the ancestral panel was inferred from the same accessions. For the new WGS evaluation all 50 target accessions were excluded upstream. Comparisons are paired within each experiment. Do not compare event rates between these panels as an estimate of the effect of the model.

## Traceback ablations and native checks

Start with the targets, seeded and stock paths above. Use two separate tsls checkouts with submodules, one for research ablations and one for the [production medoid](https://github.com/tskit-dev/tsls/pull/44). Build both for the Python 3.12 interpreter used by rice_python.

```bash
probe=$(realpath ../../tskit-dev/tsls-ablation)
native=$(realpath ../../tskit-dev/tsls-ties)
# Apply the research patch once on clean tsls 4c3aed6.
git -C "$probe" apply "$PWD/scripts/tie_probe.patch"
# Use tsls 8822338 for the production comparison.
for dir in "$probe" "$native"
do
    (cd "$dir" && uv sync --python 3.12 --group test --reinstall-package tsls)
done
rice_python scripts/tie_direction.py
for control in --probe --central --residual
do
    PYTHONPATH="$probe" rice_python scripts/tie_experiment.py "$control"
done
PYTHONPATH="$probe" rice_python scripts/tie_repeats.py
for spec in '42 0.1' '137 0.1' '284 0.1' '517 0.05' '729 0.2'
do
    set -- $spec
    PYTHONPATH="$native" rice_python scripts/tie_experiment.py --seed "$1" --fraction "$2"
done
for arm in chr3-left-t34 chr3-right-t30
do
    rice_python scripts/tie_transfer.py "$arm"
    PYTHONPATH="$native" rice_python scripts/tie_experiment.py --arm "$arm" --seed 774 --workers 2
done
PYTHONPATH="$native" rice_python scripts/tie_benchmark.py
PYTHONPATH="$native" WORKERS=3 bash scripts/path_sweep.sh medoid
rice_python scripts/tie_report.py
```

The patch is a disposable measurement instrument for the all-nodes pilot only. It overloads seed values in that checkout to select controls. The production library has no such encoding. For the original ablations the seed is 1000 times the policy index in tie_experiment.py plus the one-based query index. The repeated ablations add 20000 and use the low three decimal digits alone for the random stream, matching the first three sets of 100 seeds from path_ties.py. Endpoint and predecessor controls use the recorded winner where eligible at decisions held fixed. The listed control draws from explicit representatives when available. The branch-length check uses the single-root pilot.

The two chromosome 3 extractions retain original node IDs, times, the edges intersecting the window and the observed single mutation at each site. The genotype reader cross-checks each phased sum against the saved diploid truth. Rerun in a fresh cache when changing code or data. No individual genotypes or parent paths are committed.
