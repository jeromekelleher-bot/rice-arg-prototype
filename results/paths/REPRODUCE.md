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
