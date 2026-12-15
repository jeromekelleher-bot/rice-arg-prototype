# Adaptive diploid inference on changing ARGs

The same diploid recursion works with arbitrary haploid transition operators,
including asymmetric operators and loss at boundaries. **The component
budget can be chosen from haploid distances alone.** A local error budget
of 0.001 gave about half the dosage error of a four-component limit at
similar mean width on four human slices. The worst single-site difference
remained substantial. These experiments measure computational fidelity
to a chosen model. They do not select a biological transition law.

[Adaptive summary](results/adaptive-summary.csv) · [Individual runs](results/adaptive.csv)
· [Whole-arm traversal](results/forest-arm.csv) · [Posterior windows](results/forest-windows.csv)

## General reference

[general.py](general.py) takes an initial measure, one ALT probability per
active donor and three genotype likelihoods per event. Each step supplies
two operations on a batch of haploid rows. For a source-by-destination
matrix T these are forward(X) = XT and backward(Y) = YTᵀ. A step can
combine several operators, including a change of state space. Both
homologs transition independently given the ARG. They share the same
operator and initial weights. A transition that depends jointly on
the pair would need a different treatment.

A diploid matrix A moves to TᵀAT. The backward pass starts at ones and
uses the adjoint, even for rectangular or substochastic steps. We defer
normalisation until the next observation so that each product weight
absorbs both survival factors. The likelihood includes any loss. A
neutral event with likelihoods (1,1,1) can represent a breakpoint.
The biological choice of which transitions occur between observations
belongs to the haploid engine.

For ALT probabilities p, q = 1−p, and likelihoods L, the emission is

    q (L₀ q + L₁ p)ᵀ + p (L₁ q + L₂ p)ᵀ.

This gives at most two nonnegative products per incoming product. A
hard homozygote or missing observation needs only one. At a hard
heterozygote we orient the first homolog to REF by summing both label
orders before applying the oriented emission. The [orientation convention](METHOD.md)
yields relative phase between successive hard heterozygotes. Soft
observations contribute evidence between them. The program reports
genotype probabilities at all sites, including uncertain typed calls.
It does not assign phase links to sites whose heterozygosity is uncertain.

[Tests](test_general.py) compare the dense and unrestricted mixture
recursions with direct summation over ordered donor-path pairs. Given
a pair of paths the oracle integrates the four labelled allele pairs at
each event. It also checks the fixed-panel reference. A separate
[tsls comparison](test_overlay.py) checks absolute likelihood, relative
phase and hidden genotypes across a disappearance and return.

## Local error and its limits

[adaptive.py](adaptive.py) keeps a mixture of products of normalised
haploid vectors. When merging weights u and v, replace both products
abᵀ and cdᵀ by the product of their weighted marginal distributions
with total weight u+v. The removed matrix is

    uv/(u+v) (a−c)(b−d)ᵀ.

Its entrywise L1 norm is exactly

    uv/(u+v) ‖a−c‖₁ ‖b−d‖₁.

A shared homolog makes a merge free. Greedily take the cheapest pair
and recompute costs. By the triangle inequality the sum of costs bounds
the change in this message relative to its pre-reduction value. Reset
the budget after every event in each direction. If necessary a hard cap
forces further merges. All such overrides are counted. The cost search
is a reference implementation with quadratic pair comparisons per
iteration. K is a component count, not the numerical matrix rank.

A substochastic transition contracts unnormalised L1 distance. Subsequent
conditioning can amplify error. For two nonnegative messages with
positive masses Z and Z′, their distance after normalisation is bounded
by twice their original distance divided by max(Z,Z′). A small observation
probability can make that bound useless. Moreover, smoothing multiplies
messages from both directions. The budget gives no posterior guarantee.

### Matched comparisons

We ran 32 chains under seven reductions each. The fixed-panel controls
use the central 256 typed markers and one hidden site immediately after
each marker with a nonempty gap. Targets 0, 3, 5 and 7 share a 64-donor
panel in each of the [three original datasets](README.md). Rice and human
rows here are short sample-only controls. The other five designs use
four independent simulated genealogies each, paired across transition
laws. We retain all internal and sample nodes of the donor genealogy
after removing both held-out haplotypes. Every tree boundary and every
site is an event, including trees with no mutations.

| Chain | Mean K | Maximum K | RMS dosage difference | Maximum genotype TV |
|---|---:|---:|---:|---:|
| Human | 3.69 | 16 | 0.000943 | 0.024560 |
| Rice | 1.91 | 16 | 0.000361 | 0.006798 |
| Simulated sample panel | 2.84 | 10 | 0.000242 | 0.006014 |
| All nodes, uniform | 2.22 | 6 | 0.000014 | 0.000172 |
| All nodes, descendant-weighted | 2.21 | 6 | 0.000011 | 0.000120 |
| All nodes, nested refresh | 2.22 | 7 | 0.000019 | 0.000149 |
| All nodes, random asymmetric | 2.24 | 7 | 0.000014 | 0.000197 |
| All nodes, departure loss | 2.14 | 6 | 0.000009 | 0.000123 |

Every difference is against dense smoothing for that chain. TV is half
the sum of absolute differences over the three genotype probabilities.
The table uses a 0.001 L1 budget and cap 16. No merge exceeded the
budget here. At 0.0001, seven chains required overrides. Rows average
chains equally, with maxima over events and chains. Phase MAE excludes
chains without links. For humans the cap-four control averaged 3.64
products and had RMS dosage difference 0.001872. It uses the same
greedy comparator with zero budget and forced reductions. It differs
from the age-based merging in the [original experiment](README.md).

[Experiment settings](experiment.py) use 25 kb, 12 diploid donors,
one target, binary mutations and every third site exposed. The global
redraw probability is 1−exp(−d), d = 2e−5 per bp times length.
The weighted control uses descendant sample counts. The nested control
also applies a uniform refresh at each internal subtree at the same
hazard. Random rows are independent Dirichlet draws per interval.
Departures redistribute uniformly except in the loss control. These
are stress tests with fixed settings and little phase ambiguity in
some replicates. The settings have not been calibrated for prediction.

## Compressed operations on all active nodes

[Forest](overlay.py) maintains counts through edge differences using
[native code](overlay.cpp). Every node incident to an edge counts once,
including internal and unary nodes. At a site we mark roots, changes in
any input vector and mutation nodes. Each mark represents its subtree
minus the subtrees of its nearest marked descendants. This gives a
common partition with one integer count per region. We inherit each
nonnegative vector's values down this smaller tree.

For a dot product we multiply the two values and the count in each
region, then sum. The same counts give L1 distances and normalisers.
Restricting dot products to each allele lets us combine the left and
right products in both orientations without forming a donor-pair matrix.
Boundary transfer preserves continuing node values and zeros new nodes.
The haploid model decides how to handle lost mass and redraws.

### Chromosome 3 right arm

The [sweep](forest_bench.py) counted copies of nucleotide A across
all active nodes at each of 1,222,077 sites on the rice donor ARG
(37,870 reference haplotypes, 911,402 trees). All 62 sampled checks
matched explicit traversal. The computation used 2,441,714 root and
mutation records for 63,732,029,107 active node visits represented.
This measures allele compression alone. It took 72.7 seconds including
checks and excluding loading, with 2,230 MiB peak process RSS.

### How much do likelihood vectors compress?

We selected five 2,000-site windows and targets with exactly two
typed heterozygotes each. We used the existing tsls tree_nodes model
as a control, with the [original map](README.md), mismatch probability
0.08 at typed markers and zero at hidden sites. The control redraws
uniformly on active nodes and allows loss. Its site-based updates are
one possible source of haploid vectors.

| Start site | Mean active nodes | Mean records per vector | Mean shared regions | Median merge L1, first anchor | Median merge L1, latest anchor |
|---:|---:|---:|---:|---:|---:|
| 0 | 48,508 | 8,127 | 14,716 | 0.651 | 0.0195 |
| 305,000 | 51,431 | 7,490 | 13,037 | 0.153 | 0.00181 |
| 610,000 | 52,031 | 13,793 | 23,903 | 0.560 | 0.0271 |
| 915,000 | 52,444 | 9,461 | 16,652 | 0.434 | 0.0184 |
| 1,220,000 | 47,959 | 8,047 | 14,454 | 0.0506 | 0.00244 |

The reference enumerates haplotype pairs 00/11 and 01/10, weighting
their genotype predictions by the products of complete haplotype
likelihoods. For the compressed calculation we join four forward and
four backward vectors plus the allele vector at each hidden site.
Prefix weights use cumulative normalisers and suffix weights divide
out the prefix contribution. Both calculations share tsls haploid
inference. This comparison checks the diploid calculation.

Across 9,831 hidden sites the largest absolute genotype probability
difference was 9.57 × 10⁻¹³ or less. Recomputing the five relative
phase probabilities at 3,274 splits between heterozygotes gave maximum
absolute error below 5.37 × 10⁻¹⁴. These are repeated checks of five
links. They measure numerical agreement, not phase accuracy against truth.

Processing the compressed vectors took 2.0–5.9 seconds per window,
including 0.20–0.47 seconds inside the posterior calculation. Preparing
the haploid messages and reference took another 4.5–9.6 seconds,
excluding loading, slicing and indexing. Peak process RSS was 6,872 MiB.
These timings on a shared VM suggest focusing on building and reusing
the common partition. Region counts alone do not measure memory savings.

### Can we discard a phase alternative?

After the second heterozygote we tried replacing the two forward
products by one at each hidden site independently, keeping the backward
message fixed. Swapping the second pair to 10/01 puts REF on the
first homolog at the latest heterozygote. It preserves the exact
unlabelled prediction and reduces median oriented merge cost in every
window. **None of 4,395 candidates met the 0.001 budget under either
orientation.** Forcing the latest-anchor merge gave a worst same-site
genotype TV of 0.0326. These trials do not propagate previous errors.

The arm-wide sweep and the windows establish distinct parts of the
calculation. A full adaptive all-node arm run still needs a compressed
haploid transition and its adjoint integrated with mixture updates.
The windows provide no evidence yet that a small rank suffices along
that entire arm.

## Reproduction

Use the [data and environment instructions](README.md) for the rice
inputs and human chromosome 22 download. From this directory run

```sh
export UV_PYTHON="$PWD/../work/a2/bin/python"
export OPENBLAS_NUM_THREADS=1
make test
uv run python prepare.py /tmp/dip --rice ../.. --human /tmp/dip/human.gz
./adaptive.sh /tmp/dip
./forest.sh /tmp/dip
```

The last script reuses /tmp/dip/forest--1.csv if present. Remove that
cache to time the arm sweep again.
