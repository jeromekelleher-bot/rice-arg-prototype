# Compressing the individual factors of a diploid HMM

The most useful result is that we can **share updates without averaging
away donor differences**. On the right arm of rice chromosome 3 this took
19.12 seconds per diploid with a tree partition, compared with 40.84
seconds for the earlier two-component calculation. The largest change
in any hidden genotype probability was 3.85 × 10⁻¹⁴ or less. A control
using only marker haplotypes was faster still. The experiment supports
sharing updates between donors. It gives little reason to require tree
connectivity for those updates under a uniform donor model.

[Per-target measurements](results/tree-targets.csv) ·
[Summary](results/tree-summary.csv) ·
[Original experiment](README.md) · [Diploid recursion](METHOD.md)

## Comparison

We reused the same eight masked WGS targets, 37,870 donors, 18,910 typed
genotypes and 1,203,167 hidden sites per target as the initial full-arm
benchmark. All methods use the same uniform donor refresh probabilities,
NAM map and 0.08 typed mismatch probability. Phase is removed before
inference. The reference keeps two oriented products of haploid vectors
with a separate value for each donor. Its phase-history merging is still
an approximation. Here we isolate changes due to compressing each vector.

| Calculation | Groups per block | Seconds per target | Peak MiB | Dosage RMSE | RMS change from reference |
|---|---:|---:|---:|---:|---:|
| Original donor vectors | 37,870 | 40.84 | 5,053 | 0.08580 | 0 |
| Tree, affine updates | 3,226 | 19.12 | 5,141 | 0.08580 | 2.37e−16 |
| Marker haplotypes, affine updates | 531 | 17.11 | 5,073 | 0.08580 | 2.46e−16 |
| Tree, group means | 3,226 | 4.92 | 855 | 0.08749 | 0.04662 |
| Marker haplotypes, group means | 531 | 2.87 | 433 | 0.08833 | 0.04944 |
| Tree, group means with 32 flanking markers per side | 8,310 | 8.79 | 1,693 | 0.08453 | 0.03929 |
| Marker haplotypes, group means with 48 flanking markers per side | 3,267 | 5.17 | 857 | 0.08458 | 0.03932 |
| Tree, group means with 128-marker blocks | 10,367 | 12.00 | 1,878 | 0.08444 | 0.03654 |

Blocks contain 32 typed markers unless specified. Each row scores
9,625,336 hidden genotypes. RMSE compares dosage to WGS. RMS change
compares dosages to the original two-component predictions. The
48-marker control was chosen after seeing group counts, to give a
similar storage budget to the first tree partition. At this budget,
a longer marker context recovered more of the reference predictions
than adding tree connectivity. All comparisons are exploratory.

The tree projection without flanks changed 17,746 hard genotype calls
and moved 14,651 dosages by more than half a copy. Some posterior
probabilities moved by almost one. Even the 128-marker projection,
which has the lowest aggregate RMSE in this table, changes individual
predictions substantially. It defines a different copying model.

The two-component tree affine run agreed with the original adjacent
phase probabilities to within 1.12 × 10⁻¹⁴. Both missed 941 of 3,462
links. Target 3 supplied 3,165 of these links. Switch error compares
against previously phased WGS. On this target the affine run took 30.08
seconds compared with 52.38 for the reference. On target 5, with only
five heterozygotes, they took 14.63 and 34.84 seconds.

We also ran **all 16 phase configurations** on target 5. There is no
phase reduction in this case. The tree affine calculation reproduced
the exact full-arm posterior to 3.18 × 10⁻¹⁴ maximum absolute genotype
probability error in 49.16 seconds versus 131.16 originally. It used
6,733 MiB peak RSS. Only this low-heterozygosity target has an exact
full-panel comparison.

## What we compress

[Panel compilation](tree_panel.py) labels every leaf of the middle
marker's marginal tree by its reference haplotype in the block, optionally
including flanks. A [minimum-change reconstruction](partition.cpp)
propagates sets of optimal labels up the tree, then inherits a parent's
label whenever optimal. Each connected constant-label component with
samples becomes a group. A group can exclude nested components. We
check every member against the representative haplotype. The control
combines equal haplotypes irrespective of tree position. No target data
are used for either partition.

**Group means.** [The projected smoother](tree_smooth.py) keeps one
per-donor probability for each group. Dot products and normalisation
use group multiplicities. At a boundary we average within each receiving
group using its overlap with the old groups. This is equivalent to
uniformly resampling within the old group then within the new group just
before the first typed observation of the new block. The reverse pass
uses the reverse order. Hidden sites before this boundary belong to the
old block. We store the minor-allele carrier count per occupied group at
each site, so the [hidden-site kernel](bridge.c) needs no donor expansion.
This saves memory but loses evidence when many donors share the same
short haplotype.

**Affine updates.** [The alternative smoother](affine.py) retains the
incoming donor vector b. For donor i in group g its current value is

    f[i] = a[g] b[i] + c[g].

Initially a = 1 and c = 0. With stay probability s, group emission e
and n donors, the unnormalised update is

    a'[g] = s e[g] a[g]
    c'[g] = e[g] (s c[g] + (1−s)/n).

Normalise by summing a' times the incoming group totals plus c' times
group sizes. This works independently for every homolog and component.
We materialise the individual values at heterozygotes for the usual
phase branching and merging, then restart the affine representation.
We also materialise values at block boundaries and for hidden-site
contractions. This preserves within-group variation and makes
homozygous updates proportional to group count. It leaves substantial
work linear in donor count.

**Interpretation.** The affine version stores full checkpoint vectors
and reads the original carrier index. Its memory use is similar to the
reference. Reducing groups by a further factor of six with the
sequence-only control gave a much smaller runtime improvement.
The next experiment should profile the hidden-site contractions and
test computing them from group sums plus within-group corrections.
The tree may matter more for a transition model that explicitly uses
ancestry. This experiment used the tree for compression only.

## Reproduction and limits

Run from the repository root with the cached rice inputs described in
the [baseline instructions](README.md). Only rice inputs are needed
for this follow-up. The VM's work/a2 environment has Python 3.12,
NumPy, tskit, msprime, tsls 0.1.0a2 and pytest.

```sh
export UV_PYTHON="$PWD/work/a2/bin/python"
make -C diploid test
uv run --with scipy python -m pytest -q tests diploid
cd diploid
./tree_benchmark.sh /tmp/rice-diploid
```

[The driver](tree_benchmark.sh) accepts a fresh directory or the previous
benchmark cache. Use a fresh one if the panel or settings changed. The
old low-rank implementation and results are included here from
jeromekelleher-bot/tsls commit 92592f6, with a shared native bridge and
a renamed Python module to avoid clashes with the original rice code.
[The checks](test_tree.py) compare the projected model with explicit
transition matrices and phase enumeration, and the affine model with
the uncompressed smoother. [The reducer](tree_results.py) rechecks
scores from the saved probabilities and rejects affine discrepancies
above tolerance.

Times are single runs on a shared four-CPU VM with one BLAS thread per
process. Some jobs ran concurrently. Reference times are from the
earlier benchmark, so small timing differences deserve caution.
Smoothing includes checkpoint replay and hidden predictions. Panel
compilation, loading and scoring are excluded. Building the 32-marker
tree panel took 25.5 seconds once. The cache for projection occupies
569 MiB, including counts. Affine inference uses the group file and the
original 4 GB memory-mapped carrier list instead. RSS includes resident
mapped pages and is the maximum process high-water mark over the
targets. Timings and RSS describe these prototypes and the input layout.
