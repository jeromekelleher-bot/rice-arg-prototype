# Inheritance on terminal branches

**We recommend keeping ordinary copying and ending this line of production
work.** Retain these experiments as a record and close
[tsls #46](https://github.com/tskit-dev/tsls/pull/46) without merging.
The evidence does not justify adding a population-dependent inheritance
parameter to the joint model.

The strongest result was a roughly 50% reduction in hidden singleton
squared error on 1–2 Mb simulations with recent growth and inferred trees.
That comparison covered a small subset of sites. In the separate 250 kb
joint runs, the gain in overall dosage accuracy was small even under
growth on inferred trees. The adjustment could hurt under constant
population size or on true trees. We saw no consistent phasing benefit.

Across four rice arms, adjusting all projected terminal changes reduced
pooled dosage RMSE by just 0.027% (.094122 to .094097) and added 33 phase
disagreements with stored WGS phase. Beagle reached .083265. The
six-target width check below suggests that restricting the donor pool
costs more accuracy than this extension recovers.

## Research priorities

1. Recover the [hierarchical ARG-informed transition](JOINT.md) in the
   native solver and check whether it reproduces the earlier simulation
   gains over Beagle with ordinary copying.
2. Measure the cost of local donor selection against full-panel inference
   on short intervals with the transition and mask fixed. Use that result
   to guide how much selection can be removed at chromosome-arm scale.

## What changes in the HMM?

Following the [terminal mutation study](TERMINAL.md), suppose a homolog
copies sample leaf u, whose parent is p. Its probability of carrying ALT
before mismatch is

    q = s A(u) + (1 − s) A(p)

where A is the binary allele. A target lineage joining above the mutation
inherits the parental allele. For one mutation, s is its probability of
predating attachment. For multiple changes we approximate the history by
the endpoints. Roots and internal donors keep their own alleles. A mutation
on a unary ancestor above the parent is outside this rule.

At a typed marker with mismatch μ the weight for ALT is μ + (1 − 2μ)q.
The diploid update sums the compatible orientations. At hidden markers
combine independent Bernoulli draws with probabilities q on each homolog.
This integrates uncertainty before using phase evidence and preserves the
rank cap. Attachment draws are independent across sites, even on a shared
edge. This cannot capture correlated inheritance along a tract.

[tsls #46](https://github.com/tskit-dev/tsls/pull/46) takes a scalar or
per-site probability shared by all terminal changes there. No calibrated
node times enter this calculation. Its parent [#45](https://github.com/tskit-dev/tsls/pull/45)
at 15747e3 provides the conserving transition used here. Redraw uniformly
on active nodes on recombination or donor disappearance. We keep four
phase histories. The earlier [hierarchical refresh](JOINT.md) solver at
7ce0fff differs from this implementation. The comparisons below hold the
solver fixed within each experiment.

[Exact phase enumeration](../scripts/inheritance.py) on ten changing
small panels with three heterozygotes agrees with the native likelihood,
genotype probabilities and phase links to numerical precision. This is
within the rank cap. It does not measure error from merging older histories.

## Can uncalibrated edges predict sharing?

In [tsdate](https://github.com/tskit-dev/tsdate/blob/bd10714/tsdate/phasing.py#L36)
the pair of parental edges defines a singleton block. Its
[variational fit](https://github.com/tskit-dev/tsdate/blob/bd10714/tsdate/variational.py#L166-L216)
uses counts and spans to help assign a diploid singleton to a homolog.
Here the carrier is known and the question is whether a new lineage
inherits its mutation. We borrow the count and span idea on a single
donor edge. We do not date the trees or run tsdate.

* **Spectrum** uses the [donor leave-one-out estimate](TERMINAL.md)
  min(1, 2(n−1)F₂ / ((n−1)F₁ + 2F₂)) for n donors and derived counts F.
* **Edge** assumes an exponential joining time of mean one and a mutation
  uniform along a branch of relative length x. The chance of joining below
  the event is f(x) = 1 − (1 − exp(−x))/x. Solve f(x₀) = spectrum, then
  use x = x₀ (2 + C − 1)/(2 + E), where C counts clean singleton mutations
  on the same edge and E is its genomic span times their panel-wide rate
  per donor per base. Subtract the focal event. The shrinkage strength of
  two is exploratory. Endpoints zero and one stay fixed. Edge-half starts
  at 0.5. This is a relative density heuristic, sensitive to edge fragmentation.

The [screen](results/joint/inheritance-screen.csv) reuses the hierarchical
solver's common-marker posteriors from 24 simulated panels, eight diploids
each. At a hidden derived singleton with one sample mutation the dosage
is exactly s times the original posterior dosage under this extension.
Only such sites are scored here. Summed squared error on inferred trees
at the dense mask was

| Panel | Copy | Half | Spectrum | Edge | Edge-half |
|---|---:|---:|---:|---:|---:|
| 250 kb growth | 8.678 | 7.638 | 8.064 | 8.167 | 7.755 |
| 1 Mb growth | 59.567 | 32.153 | 28.745 | 28.843 | 32.263 |
| 2 Mb growth | 121.171 | 65.571 | 59.735 | 59.755 | 65.595 |
| 250 kb constant | 4.747 | 8.366 | 4.896 | 4.794 | 6.567 |
| 1 Mb constant | 6.282 | 5.543 | 6.282 | 6.282 | 4.981 |

The large gain on long growth panels comes from the population-wide
correction. Local edge density gives no consistent further benefit.

## Native joint simulation

On seeds 701–712 we reran the C solver with 2,048 donor haplotypes, eight
held-out diploids per panel, every fourth common marker (MAF ≥ 5%) and
every fourth clean singleton typed. Only clean singleton emissions vary.
The per-base hazard is 4 × 0.0004 / 2048 and mismatch is 0.0005. The
table pools all hidden dosage errors against known truth. Clean sites
depend on the genealogy, so compare columns within a row. The same calls
and masks are used across methods within each row.

| 250 kb panels | Copy | Half | Spectrum | Edge | Switches for every method |
|---|---:|---:|---:|---:|---:|
| Growth, inferred | .051162 | .051027 | .051062 | .051084 | 6 / 1,211 |
| Growth, true | .049855 | .050004 | .050135 | .050123 | 5 / 1,214 |
| Constant, inferred | .035013 | .035919 | .035051 | .035022 | 0 / 1,379 |
| Constant, true | .033400 | .034501 | .033443 | .033422 | 0 / 1,380 |

Switch counts have little power here. These are exploratory reruns of
existing simulations. No parameter was selected on a fresh test set.

## Full rice sweep

[Per-target measurements](results/joint/inheritance-rice.csv) cover 50
unphased diploids on each complete donor ARG. We rescored cached unphased
Beagle GT and DS with the NAM map, Ne 3 million, err 0.08, 1600 imputation states, cluster 0.0005 and
seed 73 as recorded in the source filename. The reader checks sample order,
positions, REF/ALT and typed counts. Phase disagreements compare consecutive
typed heterozygotes with stored WGS phase, which can be wrong.

| Arm | Hidden dosages | Beagle | Copy | Singleton | Terminal | Phase disagreements, Beagle / copy / terminal | Links |
|---|---:|---:|---:|---:|---:|---:|---:|
| 2 left | 47,452,050 | .088475 | .099736 | .099735 | .099688 | 1804 / 2110 / 2107 | 7238 |
| 2 right | 80,769,700 | .083665 | .095116 | .095115 | .095095 | 2955 / 3588 / 3582 | 13759 |
| 3 left | 64,475,700 | .082386 | .092118 | .092117 | .092097 | 2373 / 2694 / 2705 | 10391 |
| 3 right | 60,158,350 | .079332 | .090265 | .090267 | .090249 | 2273 / 2524 / 2555 | 9460 |
| Pooled RMSE | 252,855,800 | .083265 | .094122 | .094121 | .094097 | 9405 / 10916 / 10949 | 40848 |

Singleton sets s = 0.5 at full-panel minor count one only. It left switch
counts unchanged. The pooled squared error at these sites fell from
4696.5 to 4642.5 (Beagle 4646.2), with a loss on 3 right. Many rice donors
are inbred pairs. The minor-count analogue of the spectrum estimate clips
to one on every arm. Terminal uses 0.5 at every projected sample endpoint
change, including typed markers and changes made terminal by projection.
It beat copying on 110 of 200 target-arm pairs and Beagle on 18. Removing
target 3 still gives .091938 vs Beagle .080984. These pairs reuse people
across arms and are not independent replicates.

### What the compression buys and costs

We used the complete markers and targets with **approximate local donor
selection**. All 37,870 haplotypes compete in 64-typed-marker windows
spaced every 32 markers, with a final window anchored at the end. Rank
by homozygous conflicts, break ties by donor ID, then greedily choose
six complementary pairs among the best 128. For the second donor penalise
each uncovered heterozygote by one and homozygous conflicts by two.
Only unphased typed counts enter selection. This uses flanking observations
for conditioning as well as inference.

Use the union of two adjacent panels (at most 24 leaves), their branch
points and roots at each marker. Contract unary paths, map mutations to
their retained descendant and maintain node IDs. This may lose continuity
changes between marker trees and excludes many potential ancestors.
The solver still allows copying at any active retained node. It uses
the NAM map in cM with accumulated hazard 3 × 0.04 × 3,000,000 / 37,870
per cM and mismatch 0.04. A projected monomorphic hidden marker without
mutations has deterministic dosage. Keep both sides of each tree change
and combine hazards across unchanged stretches. The solver visited 33.75%
of sites on average weighted by arm size. Every hidden dosage was scored.
Checks against the full carrier index on target 0 sampled 657,160 donor
alleles across four arms with zero disagreements.

Median solve plus dosage decoding per target-arm was 1.37 s for copying
and 1.12 s for terminal under concurrent load. The four workers peaked
at up to 896 MiB each during scoring. These exclude panel preparation,
original tree loading and Beagle. Method order was fixed and Beagle
timings in the CSV are placeholders for cached predictions. No speedup
from the emission change is implied.

[Widening the panel](results/joint/inheritance-wide.csv) to 48 donors per
window (up to 96 leaves) for the first six targets on 3 right reduced
terminal RMSE from .094662 to .092873, with 1067 disagreements instead
of 1102 over 3355 links. Wide copying gave .092919 and 1088 disagreements.
Beagle gave .089574 and 969. Peak scoring memory reached 2387 MiB.
This post hoc check includes target 3, responsible for 3165 of the links.
Panel size matters more than the emission here. We cannot attribute the
gap to ARG inference alone. A useful next comparison would hold the
transition and mask fixed while varying conditioning width against a
full-donor control on short intervals.

## Reproduction

Run from the repository root. Start with the [PR 18 simulation
inputs and predictions](TERMINAL.md#reproduction) in work/joint.
For native runs use tsls at 79b5b28 built with its test dependencies
and the simulation Python environment from that study (with zarr,
msprime, tskit and NumPy). The rice runs require the validated donor
trees, WGS store, masks, map and tuned VCFs under ../rice-data/run/dev.
The projection uses 32-bit native integers and a 64-bit target mask.
The following runs serially. The recorded sweep split the 50 targets
into four strided workers per arm.

```bash
export OPENBLAS_NUM_THREADS=1
export PYTHONPATH="$PWD/../../tskit-dev/tsls-inheritance:$PWD/scripts:$PWD/diploid"
export UV_PYTHON="$PWD/work/gap/sim/bin/python"
uv run python scripts/inheritance_screen.py
for i in 0 1 2; do uv run python scripts/inheritance_sim.py "$i"; done
uv run --with scipy --with pytest python -m pytest -q
mkdir -p work/inheritance work/inheritance-wide
uv run python scripts/weights_inputs.py
uv run python scripts/weights_carriers.py
g++ -O3 -march=native -std=c++17 -shared -fPIC scripts/inheritance_panel.cpp -o work/inheritance/panel.so
uv run python scripts/inheritance_panel.py
uv run python scripts/inheritance_beagle.py
uv run python scripts/inheritance_check.py
for i in 0 1 2 3; do uv run python scripts/inheritance_rice.py "$i" 0 50; done
g++ -O3 -march=native -std=c++17 -shared -fPIC -DDONORS_PER_WINDOW=48 scripts/inheritance_panel.cpp -o work/inheritance-wide/panel.so
uv run python scripts/inheritance_wide.py
uv run python scripts/inheritance_report.py
```
