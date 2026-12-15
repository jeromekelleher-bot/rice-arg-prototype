# Which part of the ARG improves joint inference?

See [the breakpoint experiments](BREAKPOINTS.md) for the effects of tsinfer on joint inference.

**The subtree refreshes have the clearest support.** In the 250 kb
experiments they improved dosage when the only eligible donors were
samples. Adding ancestral donors to this model had an uncertain effect
on true trees and increased error on inferred trees. Adaptive merging
improved dosage slightly under either donor choice.

These are follow-up analyses of the [original experiment](JOINT.md).
We reused the 90 confirmation panels, both masks, and the original
hierarchical settings. We did no additional parameter selection.
All intervals below are paired, pointwise 95% bootstrap intervals
resampling whole panels within design. They are exploratory. The
[frozen decision](results/joint/PROTOCOL.md) still concerns the
fixed rank-four all-node model against tuned Beagle.

## Separating topology and donor eligibility

With sample-only donors, each ancestral subtree clock redraws uniformly
from the **samples** in its subtree. Branching structure therefore
affects transitions even though only sampled haplotypes emit alleles.
The tree changes at every breakpoint. Rates are normalized to the same
uniform mean local departure rate on the eligible states. Sample
donors persist, so the all-node contrast also includes the effect of
forced redraws when ancestors disappear. We cannot isolate that
mechanism from the alleles carried by ancestors here.

The full-vector sample control uses the existing haploid subtree
operator and the same diploid observation and merge rules. Its
uniform limit recovered the independent matched sample solver's
panel error totals to 1e−9. We also compared it with dense matrix
exponentials on small changing trees. Restricting donors this way
requires continuously active samples and is currently research code.

Each entry gives hidden dosage RMSE and switch count across
2,854,440 dosages and 42,919 informative links.

| Donors and transitions | Fixed rank 4 | Adaptive cap 4 |
|---|---:|---:|
| Samples, global | .165552 / 671 | .165208 / 675 |
| Samples, true hierarchy | .164421 / 665 | .163951 / 667 |
| All nodes, true hierarchy | .164904 / 673 | .164471 / 676 |
| Samples, inferred hierarchy | .164754 / 676 | .164317 / 666 |
| All nodes, inferred hierarchy | .166544 / 702 | .166025 / 708 |

* At fixed rank, moving from uniform sample copying to subtree
  refreshes reduced RMSE by 0.68% (0.50–0.88%) with true trees and
  0.48% (0.31–0.66%) with inferred trees. On true trees, the improvement
  was 0.45% at 25 markers and 1.53% at 100.
* Adding ancestral donors changed RMSE by +0.29% (−0.15 to +0.76%)
  on true trees and +1.09% (+0.56 to +1.66%) on inferred trees.
  At 100 markers on true trees the all-node/sample ratio was
  0.9975 (0.9932–1.0020). The earlier dense-marker advantage against
  uniform sample copying therefore provides little evidence for
  ancestral eligibility by itself.
* Under adaptive merging, adding ancestors changed RMSE by +0.32%
  (−0.15 to +0.81%) on true trees and +1.04% (+0.48 to +1.62%) on
  inferred trees. On inferred trees it added 42 switches, +0.098
  percentage points (+0.033 to +0.165).

See [fixed contrasts](results/joint/ablation-summary.csv), [adaptive
contrasts](results/joint/ablation-adaptive-summary.csv) and the
[matched panel counts](results/joint/ablation.csv). The global sample
control transfers the hierarchy's hazard and mismatch. The separately
tuned uniform sample model in the original report has different settings.

## Adaptive merging in tsls

With `merge_tolerance=0.001`, the solver considers both orientations
at each subsequent typed heterozygote. It repeatedly merges the pair
of products with the smallest local L1 change. It stops before the
total cost exceeds 0.001 unless more merges are needed to respect
`rank`. The two directions have independent budgets. Forced merges
can exceed the budget, and future evidence can amplify a small local
error. The implementation caches costs for pairs unaffected by a merge.

```python
results = tsls.diploid(
    index, calls, hazard, mismatch=0.0005, rank=4, merge_tolerance=0.001
)
for result in results:  # calls has one row per target
    retained = result.reductions[:, :, 0]
    forced = result.reductions[:, :, 2].sum()
```

A vector still returns one result. With the default `merge_tolerance=None`
the solver merges the oldest phase distinction. Both modes use fixed
width storage at the cap. A lower mean retained rank does not imply
a proportional runtime or memory reduction.

Compared with fixed rank four, adaptive all-node copying reduced RMSE by
0.26% (0.08–0.46%) on true trees and 0.31% (0.15–0.49%) on inferred
trees. The corresponding changes of three and six additional switches
were inconclusive. The adaptive true-ARG RMSE ratio relative to fixed
rank eight was 0.9993 (0.9978–1.0007).

The mean retained rank at reductions was 3.10 on true trees and 3.13
on inferred trees, with 20,125 and 21,668 forced pair merges across
85,815 reduction steps per source. A single step can merge multiple
pairs. The native solver and prototype agreed to within 9e−14 on
genotype probabilities, link probabilities and log likelihoods, and
within 1e−9 on the per-anchor diagnostics. See [panel measurements](results/joint/adaptive.csv)
and [paired contrasts](results/joint/adaptive-summary.csv).

## Does donor eligibility matter under recent growth?

We ran the same fixed rank-four sample hierarchy on the original six
independent 2 Mb growth replicates per donor count, with both masks.
The table reports pooled RMSE, the number of panels on which all-node
copying had lower squared error, and total switch counts.

| Donors | Markers | Samples | All nodes | All-node wins | Switches (samples / all) |
|---:|---|---:|---:|---:|---:|
| 128 | Sparse | .17388 | .17237 | 3/6 | 170 / 162 |
| 128 | Dense | .10471 | .10356 | 6/6 | 101 / 98 |
| 2,048 | Sparse | .05698 | .05568 | 2/6 | 31 / 29 |
| 2,048 | Dense | .03289 | .03148 | 6/6 | 8 / 11 |

All-node copying won on dosage in every dense replicate. The sparse
pooled advantage depended on the size of the gains in a few panels.
On the largest dense panels, adding ancestors improved RMSE by 4.29%
but produced three extra switches in 10,532 links. The [growth
summary](results/joint/growth-summary.csv) and [per-target sample
results](results/joint/growth-tips.csv) use the same donor-only true
trees and per-base settings as the previous evaluation. With only six
replicates per setting this is descriptive evidence. These experiments
change several features together, including segment length, demography,
marker selection and donor number.

We repeated the 128-donor growth panels with tsinfer using only the
reference haplotypes, checking every site position and donor genotype.
With inferred trees, all-node copying won on four of six dense panels
and two of six sparse panels. Dense RMSE was .10595 vs .10615 for the
sample hierarchy, shrinking the true-tree gain from 1.10% to 0.19%.
Sparse RMSE was .17562 vs .17475. All-node copying made 104 vs 105
dense switches and 168 vs 173 sparse switches. Both donor choices
remained ahead of transferred Beagle on dosage (.11031 dense, .18073
sparse). See the [paired inferred results](results/joint/growth-inferred.csv).

**Recommendation.** Keep both donor choices in the evaluation. The
subtree clocks can help with either. Ancestral eligibility looks
especially promising for dense growth panels with known genealogy.
The [2,048-donor inferred comparison](results/joint/growth-inferred-large.csv)
also shows why a true-tree gain need not transfer. With tsinfer 0.5.0,
dense RMSE was .03375 for all nodes vs .03346 for samples, with 10
vs 11 switches. The all-node advantage reversed in aggregate and
only three of six panels favoured all nodes. Sparse RMSE was .05640
vs .05749 (28 vs 32 switches), with four panels favouring all nodes.
Both choices beat transferred Beagle on pooled dosage at each density.
The sparse advantage was sensitive to seed 205.

## Runtime and compression on rice

The native implementation shares the sorted event schedule and
interpolated map across a batch, accumulates subtree sizes and masses
together, and skips subtree sums at uniform boundary redraws.
For adaptive merging it also caches pair costs unaffected by a merge.

The [repeated CPU benchmark](results/joint/batch-repeat.csv) compares
two independent target calls on e523f6e, the same calls on 7ce0fff,
and one two-target batch on 7ce0fff. All use fixed ranks. Each cell
is the median of three process CPU times in seconds, excluding index
construction. We rotated the order of the three configurations.
Targets 3 and 5 share each 10k-site panel.

| Window | Rank | Previous serial | New serial | New batch |
|---|---:|---:|---:|---:|
| Pilot | 2 | 6.47 | 6.13 | 6.08 |
| Pilot | 4 | 13.13 | 13.35 | 13.16 |
| Distal | 2 | 11.19 | 10.47 | 10.59 |
| Distal | 4 | 23.80 | 23.23 | 23.43 |

Median total CPU time across the four workloads was 54.52, 53.18
and 53.52 seconds respectively. All genotype probabilities, phase
links and log likelihoods matched exactly. The total batch improvement
of 1.8% over the older build was smaller than the [initial single
run](results/joint/batch.csv) suggested. The largest gains were at
rank two. The measurements show no consistent gain from sharing the
event schedule alone. Each target still incurs separate tree traversal,
checkpoint replay and message updates.

[Adaptive batches](results/joint/adaptive-rice.csv) took 13.02 vs
12.41 CPU seconds for fixed rank four in the pilot and 24.88 vs 23.46
distally. Target 3 retained 3.84 and 3.88 components on average.
It made 11 switch disagreements with either policy on the pilot and
seven vs six distally. Target 5 had no phase links in those windows.
These are single comparisons timed during other work on the VM.

### Full chromosome arm

The [adaptive rank-two run](results/joint/adaptive-arm.csv) on the
highly heterozygous target covered 1,222,077 sites, 37,870 donor
haplotypes and 1,203,167 hidden dosages in 710.8 s end to end.
The solver used 692.4 s wall time and 666.3 s CPU. Process RSS
peaked at 7,413 MiB, including the input and index. Across 6,330
reduction steps the mean retained rank was 1.994 and 9,469 pair
merges exceeded the local budget. The cap was binding almost
everywhere. Adaptive merging chiefly changed which histories survived.

| Method | RMSE | Switch disagreements out of 3,165 |
|---|---:|---:|
| Beagle | .16131 | 880 |
| Earlier sample-only merge2 | .15706 | 784 |
| All-node fixed rank 2 | .15798 | 783 |
| All-node adaptive cap 2 | .15731 | 782 |

The earlier fixed run took 1,026 s on 549fefb. Both the implementation
and merge policy changed, and host contention varied. The time
difference cannot be assigned to adaptive merging. The earlier sample
solver remained substantially faster. WGS phase provides a proxy on a
single target, so one fewer disagreement has little interpretive weight.

## Reproducing the comparisons

Use the [original environments and input files](JOINT.md#reproduction)
with the tsls branch at 7ce0fff. The updated
[run script](../scripts/joint_run.sh) includes the new controls.
To repeat just these analyses with the original simulation caches
and committed panel scores, run from the repository root with
`TSLS_JOINT` set to the absolute path of the compiled checkout.

```bash
export UV_PYTHON=$PWD/work/a2/bin/python
export OPENBLAS_NUM_THREADS=1
export PYTHONPATH="$TSLS_JOINT:$PWD/scripts:$PWD/diploid"
scripts/joint_build.sh
uv run --with scipy python scripts/joint_ablation.py
uv run --with scipy python scripts/joint_adaptive.py
uv run --with scipy python scripts/joint_ablation.py --adaptive
uv run --with scipy python scripts/joint_growth_tips.py
uv run --python work/gap/sim/bin/python --with scipy python scripts/joint_growth_inferred.py
uv run --python work/gap/sim/bin/python --with scipy python scripts/joint_growth_inferred.py --donors 2048
uv run --with scipy python scripts/joint_summary.py
```

The sample-only reference saves full vectors at every event. The
2,048-donor runs use several GiB each and run serially.

For rice, use the same local inputs as the original study. The
`--rice` option to the run script includes adaptive windows and the
full-arm measurement. To reproduce the separate CPU comparison,
set `TSLS_BEFORE` to a compiled checkout at e523f6e using the same
Python ABI and run `scripts/joint_bench.sh`. The timing script uses
local prediction arrays in `work/joint` for the cross-build checks.
