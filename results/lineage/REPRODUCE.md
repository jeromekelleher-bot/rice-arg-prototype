# Reproduction

Run in the rice checkout with the donor-only ARGs and masked-query files on the study VM. Inputs come from the [prior four-arm evaluation](../weights/REPRODUCE.md) through its input, selector and carrier-cache steps, including the original pilot carrier index, Beagle dosages, uniform sample dosages and posterior caches for the published comparators. The loader uses the original query ordering. No IBS lists enter the clade process. The paired rematch check verifies matching sample and site identities and reuses the validated donor genotypes.

Results go in results/lineage. Run in an empty work/lineage directory after changing inputs, model code or parameters. Large untracked files include sample-to-clade assignments and float32 haploid probabilities. The rice loader expects biallelic reference samples in identical order throughout. The tests use g++ and SciPy. The simulation uses the existing tsinfer 0.5.0 environment from the [pilot gap study](../pilot-100k/gap/README.md).

```bash
export OPENBLAS_NUM_THREADS=1
mkdir -p work/lineage results/lineage
g++ -std=c++17 -O3 -march=native -ffast-math -shared -fPIC scripts/lineage.cpp -o work/lineage/kernel.so
rice_python() {
    uv run --no-project --python work/a2/bin/python --with scipy==1.18.1 python "$@"
}
rice_python -m pytest -q
uv run --no-project --python work/gap/sim/bin/python python scripts/lineage_sim.py
rice_python scripts/lineage_rice.py chr2-100000-t12
rice_python scripts/lineage_rice.py distal
rice_python scripts/lineage_tune.py
rice_python scripts/lineage_controls.py
rice_python scripts/lineage_nested.py
rice_python scripts/lineage_summary.py
rice_python scripts/lineage_transfer.py
rice_python scripts/lineage_accessions.py
```

The transfer program prepares each arm in turn. Use --workers 1 to reduce memory or --report-only to regenerate tables from finished predictions. Each model directory encodes K, global multiplier, local multiplier and mismatch probability in that order. K = 0 denotes uniform sample copying. The random suffix denotes shuffled sample identities. The nested label denotes five simultaneous clade sizes with equal shares of the local rate.

## Development and transfer

Use the first 10 accessions of the chr2 pilot and the distal 100,000 retained sites of chr2 left for selection. Fit the intervals separately and rank models by the square root of their mean squared errors with equal weight per interval. Pilot and distal genotypes of the other 40 accessions take no part in this ranking.

1. Screen the full product of K in 8, 32, 128, 512 and 2048, global rate in 0.1, 0.3 and 1, and local rate in 0.3, 1, 3 and 10. Use mismatch 0.08.
2. Refine the three leading settings with mismatch 0.04, 0.08 and 0.12. Independently search uniform rates 0.1, 0.3, 1, 2, 3, 5 and 10 with all three mismatches.
3. Evaluate the winners, the original uniform sample model and the shuffled control across all 50 accessions. Test the five-level variant at the selected rates and mismatch. Compare every marginal tree with marker cuts over the first 2,000 pilot sites in the first ten accessions, using an independent fit over that short interval.
4. Use the best single-cut model and best uniform model unchanged on the full arms. Pool squared errors over hidden calls before taking the square root. Report chr2 left separately from the other three arms. Compare the same accessions across models, resampling whole accessions jointly across arms 10,000 times with seed 42. The relative target is a ratio to phased Beagle of at most 1.01. Report a percentile interval for the ratio in addition to the point estimate.

## Simulations

Each design uses 10 msprime replicates (seeds 41–50) of 250 kb with effective size 10,000, recombination 10⁻⁸ and binary mutation rate 2 × 10⁻⁸ per bp. The split design samples equally from two populations separated 5,000 generations ago. Hold out 12 diploids before simplifying and inferring a donor ARG for the 128 remaining haplotypes. Require identical donor genotypes on true and inferred trees. Retain sites variable in donors and observe 100 randomly sampled markers with frequency between 10% and 90%. Apply the same mask on both ARGs.

Use base hazard 4 × 10⁻⁴ / 128 per bp and mismatch 0.01. Compare global multipliers 0.3, 1 and 3 under uniform copying, and 0.3 or 1 with local rates 1 or 3 for K = 8 or 32. Aggregate replicate MSE equally, resampling paired replicates for intervals. These small simulations check the mechanism under two demographic histories. They do not reproduce the rice demography or marker design.

## Timing the single-cut optimisation

The arm study used the original kernel before optimising reductions. For the paired optimisation benchmark compile both revisions with the same flags on the same host. The baseline C++ source is in the first prototype commit. The same Python driver calls both libraries, alternating which runs first on each successive distinct haplotype. Query times include scaling and carrier projection but exclude loading the panel and constructing the partitions.

```bash
git show fea6cf9:scripts/lineage.cpp | g++ -x c++ -std=c++17 -O3 -march=native -ffast-math -shared -fPIC - -o work/lineage/before.so
rice_python scripts/lineage_benchmark.py --n 95 --save
rice_python scripts/lineage_benchmark.py --arm chr2-right-t40 --n 4 --save
```

The reduction change is specific to one clade scale. It limits averaging to the occupied label range, reuses counts across consecutive half intervals with the same partition and retains forward clade means during reverse replay. The generic multi-scale calculation is still the reference for nested partitions.

## Native replication

Use an independent tsls checkout of [PR #43](https://github.com/tskit-dev/tsls/pull/43), revision 12df495 (the original runs began at c154b69, before a diagnostic-only change), with its tskit submodule. The commands below assume the Python 3.12 environment used for the pilot and a sibling tsls checkout. First generate the reference predictions above, including both rematches. The native run writes scratch probabilities to work/native.

```bash
tsls_dir=$(realpath ../../tskit-dev/tsls)
(cd "$tsls_dir" && uv sync --python 3.12 --group test --reinstall-package tsls)
PYTHONPATH="$tsls_dir" rice_python scripts/native_clade.py
for arm in chr2-right-t40 chr3-left-t34 chr3-right-t30 chr2-left-t24 chr2-right-t40-rematch chr3-left-t34-rematch
do
    PYTHONPATH="$tsls_dir" rice_python scripts/native_clade.py "$arm" --limit 5
done
rice_python scripts/tie_report.py
```

Omit the limit to check all 50 diploids on an arm. The report script also summarises the tie experiments if present.
