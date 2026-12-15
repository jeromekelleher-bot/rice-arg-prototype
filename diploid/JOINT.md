# Joint imputation and phasing on the donor ARG

See the [follow-up on donor eligibility, adaptive ranks and throughput](FOLLOWUP.md).

**The hierarchical model passed both frozen simulation criteria.** On
90 new 250 kb panels it reduced hidden dosage RMSE by 5.08% and made
191 fewer phase switches than tuned Beagle 5.5. The inferred donor ARG
retained most of the gain. How much the genealogy adds depends on marker
density. A well calibrated joint sample-copying model came close overall.

The [plan](PLAN.md) builds on [the phased study](../results/allnodes/README.md).
The [frozen protocol](results/joint/PROTOCOL.md) and fitted settings were
committed at b74aa2a before generating confirmation data. The research
implementation established the result. [tsls #45](https://github.com/tskit-dev/tsls/pull/45)
repeats the prediction with a native implementation and runs the longer
growth and real rice evaluations.

## What is the model?

Each of two exchangeable homologs follows a Li–Stephens copying path.
The donor set comprises all nodes incident to an edge in the local
genealogy, including ancestors and roots. Both paths start uniformly.
They move independently conditional on the donor ARG. A global clock
allows a redraw onto any active node. Each ancestral subtree also has
a local clock that redraws uniformly within it when the current donor
belongs to it. Closely related donors share more clocks. We normalize
the local rates to unit mean departure under uniform copying before
applying the fitted multiplier. The weighting uses topology alone.
It ignores branch lengths and coalescence between the two query paths.

Apply these clocks on every uninterrupted tree interval, keep continuing
donors across boundaries and redistribute departed mass uniformly.
Local alleles follow mutations down the current tree. At typed sites
allow independent per-homolog mismatch, multiply the two allele
probabilities and sum the compatible orientations of the unphased
genotype. Hidden calls copy directly. Smoothing returns genotype
probabilities and expected ALT count. Between successive typed
heterozygotes, choose the more probable relative orientation and chain
the decisions up to a global swap. This optimizes individual links.

The exact pair prediction is Tᵀ A T for haploid transition T and pair
mass A. We transport a nonnegative mixture of paired haploid vectors.
Heterozygotes branch into both orientations. Merging older phase histories
at a fixed rank approximates their joint distribution. Tree compression
groups donors over a tile of events while retaining within-group residuals
and their cross-products. These terms matter when the forward and backward
messages are multiplied. The solver avoids a dense donor-pair matrix.

## Fresh simulation results

Each design (panmictic, split, recent admixture) contributed 30 independent
panels with 128 phased donor haplotypes and 12 held-out diploids.
We scored both nested masks of 25 and 100 common donor markers. Targets
enter as allele counts or sorted unphased VCF genotypes. Beagle sees the
12 targets together, ARG-LS sees each separately. Sites must segregate
among donors. The true donor tree supplies information unavailable to
Beagle. The tsinfer comparison uses the same donor genotypes and masks.

| Method | Hidden dosage RMSE | Typed switch error |
|---|---:|---:|
| Beagle default | 0.211015 | 1.957% |
| Beagle tuned for dosage | 0.173736 | 2.013% |
| Sample-only, tuned | 0.165243 | 1.598% |
| All-node conserving | 0.165840 | 1.584% |
| All-node continuous global | 0.165846 | 1.584% |
| Hierarchy, true ARG, rank 4 | **0.164904** | **1.568%** |
| Hierarchy, inferred ARG, rank 4 | 0.166544 | 1.636% |

Across 2,854,440 hidden dosages the primary RMSE ratio was **0.9492**
(95% interval 0.9411–0.9570), with lower RMSE on 83/90 panels.
There were 673 vs 864 switches among 42,919 links, a difference of
**−0.445 percentage points** (−0.564 to −0.328). Upper limits cleared
the predeclared thresholds of 1 and +0.5 points. We resampled panels
10,000 times within design, keeping targets, masks and methods together.
[Panel scores](results/joint/confirm-pairs.csv) and [intervals by design
and density](results/joint/confirm.csv) retain the paired comparisons.

* At 25 markers switch error was 5.25% vs 7.55%. At 100 it was
  0.739% vs 0.765%. Most of the phase improvement came at low density.
* Inferring the ARG raised RMSE by 0.995% (0.647–1.341%). The ratio
  against calibrated sample copying on the true ARG was 0.9979
  (0.9944–1.0015), inconclusive overall. At 100 markers it was 0.9803
  (0.9754–0.9853), at 25 it was 1.0029. Hierarchy improved over
  continuous global copying by 0.57%. The grandparent alternative
  scored 0.164892, effectively tied. These [secondary contrasts](results/joint/contrasts.csv)
  have pointwise intervals and cannot establish a unique best kernel.
* Using Beagle phase followed by haploid hierarchical imputation gave
  RMSE 0.174003. Supplying true phase gave 0.155397. Joint inference
  recovers part of the gap.
* RMSE improved over tuned Beagle in all four donor minor-allele-count
  bins, from 0.0942 vs 0.1000 for singletons to 0.2400 vs 0.2528 for
  counts 26–64. In the least confident phase bin 54.9% of 461 calls
  were correct against 54.8% predicted. For 37,325 links above or at
  99% confidence, 99.965% were correct against 99.937% predicted.
  In [strata](results/joint/strata-summary.csv) the two metrics are
  hierarchy and Beagle RMSE for MAC, predicted and observed correctness
  for confidence, RMSE and switch rate for default, and RMS dosage
  and mean absolute link shifts between ranks 2 and 4 for rank.

We used panels 0–9 per design for [training](results/joint/training.csv)
and 10–39 for [development](results/joint/dev.csv). The total cumulative
hazard was position in bp × 0.0004 / 128 times 1 or 4 respectively at
25 or 100 markers, split equally between global and local clocks.
Mismatch was 0.0005. The 27 Beagle settings per density selected Ne 40,000,
cluster 0, imp-step 0.005, imp-segment 0.1 and error 0.0005 or 0.002.
The best training switch rates alone came from Beagle Ne 10,000
(6.79%, 0.696%) and hierarchical global/local multipliers 1/1 with
mismatch 0.0005 or 0.002 (5.07%, 0.705%). We kept the dosage selections.

## How much does approximation matter?

[Native checks](results/joint/native.csv) on both ARG sources and every
confirmation target gave maximum differences below 6.1e−14 for genotype
probabilities, 1.8e−14 for links and 8.2e−14 for log likelihood relative
to the prototype at the same rank. This checks implementation agreement.
Exact small cases are in [the tests](../tests/test_joint.py).

[Rank 2, 4 and 8](results/joint/sensitivity.csv) gave RMSE 0.165425,
0.164904 and 0.164586, with 690, 673 and 670 switches. Rank four had
genotype Brier score 0.04935 and link Brier score 0.01147. The rank
effect on RMSE is comparable to the gap against tuned sample copying.

On [15 panels](results/joint/rank-summary.csv), the RMS dosage change
from rank 16 was 0.0141 at rank 4 and 0.00765 with adaptive rank capped
at 4. The latter averaged 3.15 components at reductions and forced 3,680
merges. Its local 0.001 budget gives no bound on smoothed error.
Rank 16 is also approximate. The [follow-up](FOLLOWUP.md) ports adaptive merging to tsls.

An independent full-vector [posterior diagnostic](results/joint/flow.csv)
on those panels agreed with tiled genotype probabilities within 1.7e−14.
Averaging per target and panel, internal nodes carried 31.2% and 28.8%
of hidden copying probability at 25 and 100 markers on true ARGs and
38.8% and 33.9% on inferred ARGs. The other columns sum per-homolog
interval probabilities of forced departures, global refreshes and
local refreshes without a global refresh. Multiple events within an
interval can contribute only one hit of each recorded kind.

## Transfer to 2 Mb with recent growth

Six fresh replicates per donor count, eight targets each, used every
12th or fourth common marker. We transferred the sparse and dense
settings without refitting. Each cell gives RMSE and switch percentage.

| Donors | Mask | Beagle default | Beagle transferred | Matched samples | Hierarchy |
|---:|---|---:|---:|---:|---:|
| 128 | Sparse | .1923 / 6.21 | .1807 / 6.24 | .1760 / 5.03 | .1724 / 4.66 |
| 128 | Dense | .1238 / 1.25 | .1103 / 1.20 | .1080 / 1.11 | .1036 / 0.94 |
| 2,048 | Sparse | .0599 / 1.03 | .0580 / 1.03 | .0573 / 0.83 | .0557 / 0.83 |
| 2,048 | Dense | .0353 / 0.123 | .0345 / 0.133 | .0341 / 0.095 | .0315 / 0.104 |

Hierarchy had the lowest dosage error in all four [comparisons](results/joint/growth-summary.csv).
On the larger dense panels it made 11 switches against 10 for matched
sample copying across 10,532 links. These are descriptive results
with few replicates and no new Beagle tuning for long intervals.

## Real rice ARGs

These are masked WGS evaluations on inferred genealogies with 37,870
donor haplotypes. We used the NAM map, hazard multiplier 3 split equally,
mismatch 0.04 and 96-event tiles without tuning the joint model on rice.
Switch counts measure disagreement with WGS phase, which can itself be
wrong. The most heterozygous stress case (target 3) supplies almost all
the phase information. [Individual measurements](results/joint/rice.csv)
include the 2,000-site distal check and the original tuned unphased
Beagle calls rescored on the same sites. Beagle saw the full source
panel, giving it additional flanking data on cropped windows.

| Region | Target | Hierarchy RMSE | Beagle RMSE | Switches (hierarchy / Beagle) | Links |
|---|---|---:|---:|---:|---:|
| Chr 2 pilot, first 10k | 0–7 pooled | .06428 | .05917 | 12 / 14 | 38 |
| Chr 2 distal, first 10k of last 100k | 0–7 pooled | .09475 | .09765 | 7 / 10 | 29 |
| Pilot, 97,959 | 3 | .14439 | .14634 | 80 / 92 | 332 |
| Pilot, 97,959 | 5 | .01555 | .00861 | — | 0 |
| Distal, 100,000 | 3 | .17158 | .17096 | 51 / 52 | 168 |
| Distal, 100,000 | 5 | .01982 | .01613 | — | 0 |
| Chr 3 right arm, 1,222,077 | 3 | .15798 | .16131 | 783 / 880 | 3,165 |

Excluding target 3, pooled 10k RMSE was worse on both windows
(.03729 vs .03029 and .08737 vs .08233), with only eight links left.
The arm result covers **one** target and 1,203,167 hidden dosages.
The earlier [sample-only merge2 run](results/targets.csv) on that target
gave .15706 and 784 disagreements in 52 s of solver time. The genealogy
provided little benefit there and cost substantially more. The rice
comparison cannot separate ARG error from other model and data differences.

### Compression and cost

We used rank four for the windows and rank two to limit the cost of the
arm. The latter ran in 1,003 s of solver wall time (1,026 s including
input and index construction), peaking at 7,367 MiB process RSS.
The ARG contained 1,240,308 total nodes and 44,688,723 edges. A dense
pair matrix at even 52,150 active donors would take 20.3 GiB in doubles
for one message.

A [partition-only replay](results/joint/widths.csv) of the native code
counted 25,056 tiles. At tile starts the mean active count was 52,150
(maximum 54,957). Each haploid factor used a shared partition averaging
2,496 groups (maximum 26,305), a 20.9-fold ratio of means. Groups include
incoming nodes. This measures the within-tile update width. Residuals
still require linear storage. The event-weighted mean was 3,619 records
per factor. Saving every grouped forward vector would cost 35.4 GB
per lane. Instead triangular replay uses 224 checkpoint slots, up to
376 MiB of active-vector payload across all four lanes. This estimate
excludes allocator capacity, work arrays, input, event index and output.

The pilot and distal long windows took 180–198 and 225–274 s per target
respectively. These and the arm used tsls 549fefb. The 10k windows and
final confirmation checks used e523f6e, which reuses overlap calculations
within tiles. A separate distal 2k comparison went from about 4.0 to
2.8 CPU seconds per target with genotype differences below 1.5e−14.
Shared-host times vary. We have no full-arm timing for the optimization.
The next performance work should reuse the event schedule across
targets and profile the largest partitions before increasing rank.

## Reproduction

Run from the research repository root with Java, a C++17 compiler,
uv, and the checked Beagle 5.5 jar at `work/beagle.jar`. Use a fresh
`work/joint` directory to avoid reusing generated calls. The script
regenerates tables in `diploid/results/joint`. It expects the PR #19
analysis environment with numpy, tskit, msprime and tsls 0.1.0a2
(`UV_PYTHON`, default `work/a2/bin/python`) and a simulation environment
(`SIM_PYTHON`, default `work/gap/sim/bin/python`) with tsinfer 0.5.0,
msprime 1.4.5 and tskit 1.0.4. Use the same Python ABI for the native
extension. Initialize the tsls submodules and build with
`uv sync --group test --group lint` in the tsls checkout.

```bash
export TSLS_JOINT=/absolute/path/to/tsls-joint
scripts/joint_run.sh
```

Add `--rice` to include the rice evaluations, which also require the
existing donor ARGs, masks, maps and cached Beagle VCFs under
`../rice-data/run/dev`, plus the [all-node inputs](../scripts/an_data.py)
in `work/gap` and `work/weights`. The [partition measurement](../scripts/joint_partition.sh)
builds a disposable instrumented extension from the tsls checkout.
It only counts groups and produces no predictions. Timings are
machine-specific. The native API currently accepts biallelic hard calls
and rank caps 2 and 4. A C++ compiler is needed for the Python build.
