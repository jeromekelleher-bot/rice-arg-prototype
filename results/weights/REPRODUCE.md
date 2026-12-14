# Reproducing the weighted copying evaluation

Run from the root of rice-arg-prototype. This extends the [pilot subtree study](../pilot-100k/subtrees/README.md) and [arm comparison](../rice-arms/README.md). It requires their local data, including the masked queries, fitted NAM maps, validated tree sequences, Beagle VCFs, cached a2 assessments and pilot panel and prediction files. Large inputs, individual genotypes, imputed haplotypes, binary libraries and carrier caches stay outside Git.

Use a CPython 3.12 environment with the dependencies in the existing `work/a2` environment, NumPy 2 and a sibling [weighted tsls checkout](https://github.com/jeromekelleher-bot/tsls/tree/4be6531). Build the extension in that checkout before importing it. Use the same interpreter minor version for both environments. These are the commands on the evaluation VM.

```bash
export OPENBLAS_NUM_THREADS=1
export TSLS=../../tskit-dev/tsls
(cd "$TSLS" && git submodule update --init --recursive && uv sync --group test --reinstall-package tsls)
mkdir -p work/weights results/weights
g++ -O3 -march=native -ffast-math -shared -fPIC scripts/weighted_ls.cpp -o work/weights/weighted.so
g++ -O3 -march=native -ffast-math -shared -fPIC scripts/leaf_ls.cpp -o work/weights/leaf.so
run_rice_python() {
    uv run --no-project --python work/a2/bin/python python "$@"
}
run_rice_python scripts/weights_bench.py > work/weights/release.csv
export PYTHONPATH="$TSLS"
run_rice_python scripts/weights_bench.py > work/weights/current.csv
cat work/weights/release.csv > results/weights/benchmark.csv
tail -n +2 work/weights/current.csv >> results/weights/benchmark.csv
run_rice_python scripts/weights_inputs.py
run_rice_python scripts/weights_select.py
run_rice_python scripts/weights_carriers.py
run_rice_python scripts/weights_run.py ibs-fixed-tree_nodes ibs-pool1-tree_nodes ibs-union-tree_nodes
run_rice_python scripts/weights_screen.py
run_rice_python scripts/weights_tune.py
run_rice_python scripts/weights_confirm.py
bash scripts/weights_transfer.sh
WORKERS=4 bash scripts/weights_native.sh
```

The transfer driver uses two threads by default. The native driver shares one index across threads. Set `WORKERS=1` to minimize peak memory. A large native run may write restart checkpoints to temporary storage and replay intervening snapshots. The batches span a single HMM run. No independent chunk likelihoods are stitched together.

The drivers cache one probability vector per distinct typed haplotype per model. The projected and native arm runners check fingerprints for the model inputs. Start with a fresh `work/weights` when changing the source data, selector, compiled code or underlying checkpoints. The development screen uses the first 10 masked accessions and reports the other 40 separately. It also uses the last 100,000 retained sites on chr2 left, using windows with midpoints inside this interval. That screen is a separate fit. Every full arm uses its complete set of observations.

The independent implementation projects a sample-only prior onto the union of donors ever assigned nonzero mass. Outside that union all forward values are zero. With samples continuously present, repeated missing-site transitions with a common distribution collapse to a transition with stay probability equal to the product of the individual stays. Both sides of every distribution boundary are retained. The C++ implementation stores a checkpoint every 256 knots and replays each block on the reverse pass. Only the posterior is compared across implementations, since the common missing-site emission factors cancel there.
