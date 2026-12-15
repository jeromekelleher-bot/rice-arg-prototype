# Which properties of the inferred genealogy matter?

See [terminal mutation inheritance](TERMINAL.md) for singleton placement and dosage calibration.

These experiments follow the [breakpoint study](BREAKPOINTS.md).
They use simulated truth to separate three changes that occur together
in inference. Local clades can be lost or misplaced, ancestral identities
can change across trees, and simplification can remove segments of a
copying haplotype even when its lineage survives.

**Singletons accounted for 55% of the additional dense squared error on four fresh 2 Mb growth panels.** Retaining unary ancestry in simulated trees also helped dosage. The most informative
negative control is the projection onto shared clades. With local topology
held fixed, exchanging the true continuity of those clades for tsinfer's
continuity changed little. The biggest concentration of phase errors was
where a target changed which ancestral lineage it first shared with donors.

## Direct inference comparison

Each row compares the same target genotypes, donor haplotypes, masks and
solver. Smaller values are better. The true baseline is the ordinary
simplified donor genealogy. The last column counts switches with true and
inferred trees respectively.

| Donor haplotypes | Mask | True RMSE | tsinfer RMSE | Relative change | Switches / links |
|---:|---|---:|---:|---:|---:|
| 128 | Thin | .23207 | .23187 | −0.09% | 173 → 166 / 2,410 |
| 512 | Dense | .05424 | .05505 | +1.49% | 36 → 41 / 20,498 |
| 512 | Sparse | .09527 | .09589 | +0.65% | 77 → 80 / 6,612 |
| 20,000 | Dense | .02581 | .02526 | −2.14% | 1 → 1 / 424 |
| 20,000 | Sparse | .06612 | .06625 | +0.20% | 5 → 5 / 113 |

At 512 donors the dense increase was consistent across panels (18/24,
paired 95% interval +0.67% to +2.28%). The sparse interval ran from
−0.22% to +1.48%. Sites with donor minor allele frequency below 5%
accounted for 44.7 of the 59.1 additional dense squared-error units.

The 20,000-haplotype pilot has only four 100 kb replicates. The dense
direction was split two to two, with much of the apparent gain coming from
seed 402. All four sparse comparisons slightly favoured truth. Short windows
give little information about long-range phasing. Different span, history
and masks preclude reading these rows as a scaling curve.

## What happens at a difficult phase link?

After prediction, trace each target homolog up the full simulated tree to
the first node with a donor descendant. A link is marked changed when
either homolog has a different such node at the two typed heterozygotes.
This measures an endpoint change. It misses changes that reverse inside
the gap and can reflect changes on the donor side.

| Mask | Changed links | Inferred errors on changed links | Inferred errors on stable links | New / fixed on changed links | New / fixed on stable links |
|---|---:|---:|---:|---:|---:|
| Dense | 1,037 / 20,498 | 34 (3.28%) | 7 (0.036%) | 5 / 0 | 0 / 0 |
| Sparse | 836 / 6,612 | 61 (7.30%) | 19 (0.33%) | 13 / 5 | 2 / 7 |
| Thin | 795 / 2,410 | 134 (16.86%) | 32 (1.98%) | 10 / 14 | 2 / 5 |

“New” and “fixed” compare the very same links with the simplified true
baseline. Even for gaps of 10–30 kb, inferred dense error was 11/407
with changed attachment and 4/3,678 with stable attachment. The direction
holds within each of four gap bands in all three masks. The true baseline
already makes 29 errors on changed dense links. Most of the difficulty
therefore predates inference. The five additional dense errors are too few
to establish a general phasing penalty.

For dosage, consider the set of donors below each attachment. Among dense
hidden genotypes, 223,338 had at least one multi-donor set absent as a
clade in the inferred tree. These accounted for 29.1 units of extra squared
error. The 141,362 with a multi-donor set and all sets recovered contributed
only 1.7. The remaining 303,188 with two singleton attachments contributed
28.3. This is a descriptive classification. The surrounding haplotypes and
the opportunities for missing a clade differ across groups.

## Interventions on true topology

We cut each panel at the median coalescence time weighted by the length
of sequence over which each internal node branches. The 512-donor cut was
around 232 generations under growth and 77 at constant size on the
projection subset. “Ancient” here includes everything older than the cut.
The treatments remove an equal share of internal nodes on average over
position, apart from retaining the local root. They change very different
amounts of branch length and numbers of descendant samples.

| Removed from 512-donor truth | Dense RMSE change | Sparse RMSE change |
|---|---:|---:|
| Recent half | +0.25% | +0.09% |
| Ancient half | +2.82% | +2.84% |
| Random half in expectation | +0.61% | +0.80% |
| Nothing, remap mutations only | ≈0% | ≈0% |

Collapse bypasses removed nodes and remaps mutations by parsimony with
the ancestral allele fixed. The dense intervals were +1.95% to +3.69%
for ancient collapse and −0.29% to +0.81% for recent collapse. Removing
the deep backbone makes some old alleles require many independent
mutations. It also removes many useful intermediate copying states.

A second test makes 16 nearest-neighbour interchanges in every tree,
using the same node priorities along the sequence. Each swap crosses an
unmutated internal edge and respects node times. Both age treatments
retain binary trees, all active node IDs, local node alleles and the
mutation count. Effects were below 0.04% in absolute value on the
12-panel subset. This probes a modest amount of error on unmutated edges.
It does not replicate the large loss of deep structure in the collapse
experiment. The evidence supports a role for the deep backbone but gives
little reason to prioritize every old local split.

## Cross-tree identity

The [projection](../scripts/joint_projection.py) intersects the sets of
descendant clades in every overlapping pair of marginal trees. Rebuild
two trees with exactly that shared hierarchy, one with each source's node
identities. Apply identical parsimony rules. This needs the true donor
genealogy and serves only as a control.

On twelve 512-donor panels the common hierarchy with true IDs increased
dense RMSE by 2.74% relative to full truth. Changing to inferred IDs
then changed dense RMSE by +0.01% (−0.22% to +0.27%) and sparse by
+0.20% (−0.10% to +0.52%). On the 128-donor panels the identity effect
was −0.02%. The experiment cannot assess continuity of clades absent in
either source. It weakens the earlier hypothesis that identity changes
among recovered clades drive the overall loss.

As a stronger perturbation, replacing every recent or every ancient node
ID every 50 kb leaves all local relationships intact. On the thin panels
this raised RMSE by 1.06% or 0.77% respectively. The model is sensitive
to artificial fragmentation even where the realistic identity contrast
is small.

At 512 donors, the 50 kb cuts cost 0.92% for recent identities and
2.22% for ancient identities on dense markers. Fragmenting every
inferred ancestor cost 1.54%. Removing every true internal node with
no mutation anywhere in its span cost 0.70%. A mutation-free segment
can carry information through its linkage to other sites.

## Unary ancestry and allele placement

We simulated the 128- and 512-donor cohorts with
`coalescing_segments_only=False`. A node that branches at one position
can continue with a single child elsewhere. Ordinary simplification
removes these segments. Comparing outputs derived from the same
simulation keeps the recombination history, mutations and genotypes
paired. Rerunning the simulator with the flag changed can give a
different history even at the same seed.

| Treatment at 512 donors | Dense RMSE change | Sparse RMSE change | Dense / sparse phase errors |
|---|---:|---:|---:|
| Simplified truth | — | — | 36 / 77 |
| Retain every unary node after removing targets | −6.92% | −4.83% | 35 / 66 |
| Retain only nodes branching among donors somewhere | −4.88% | −3.50% | 35 / 68 |
| Same restriction, young nodes only | −2.11% | −1.90% | 33 / 78 |
| Same restriction, old nodes only | −3.33% | −1.78% | 36 / 74 |
| Retain only nodes lost on removing targets | −3.42% | −2.67% | 35 / 74 |
| Extend haplotypes from simplified truth | −3.17% | −2.77% | 37 / 72 |

**The first gain is optimistic.** Nodes that disappear on removing targets
can reveal where a held-out homolog attached. The donor-branching filter
removes this obvious source of leakage, although the full simulated
ancestral segments remain privileged information. Its dense improvement
was seen on 21/24 panels (95% interval 3.55%–6.06%). A separate control
using only the simplified donor genealogy, tskit's `extend_haplotypes`
after estimating mutation times, also helped. It gave no consistent
improvement starting from tsinfer (+0.11% dense and +0.61% sparse).
Retaining raw tsinfer unary nodes also did poorly (+1.30% and +0.96%
versus processed tsinfer). The raw comparison includes differences in
root processing.

On the twelve-panel subset, push mutations down unary chains until
they reach a branching node or sample. This makes the unary copies carry
the earlier allele at more sites and raises dense RMSE by 3.78% relative
to retaining simulated placement (all twelve worse). Parsimony on the
same trees raised it by 0.51%. The choice of allele along a unary path
matters even with the whole path and donor genotypes held fixed.

## A practical test on inferred trees

Insert one persistent parent directly above each donor sample before its
terminal mutations (`tip-map`). A copying path can then track the donor
over a long tract without predicting every private allele. A control
moves terminal mutations up to that parent (`clone-map`), duplicating
the sample's allele. A simpler dosage-only control halves the expected
minor allele count at sites with a single minor copy in the panel
(`half`). This control leaves the phase posterior unchanged. The factor
of one half is a diagnostic choice, with no fitted parameters.

| Growth history and span | Panels | Dense tsinfer RMSE | With parent | Singleton correction |
|---|---:|---:|---:|---:|
| Recent growth, earlier 2 Mb | 6 | .03317 | .03156 | .03144 |
| Recent growth, new 250 kb | 6 | .04861 | .04871 | .04834 |
| Constant size, new 250 kb | 6 | .03457 | .03651 | .03563 |

All three rows use 2,048 donors. Both interventions improved dense and
sparse dosage on all six earlier 2 Mb panels. Adding parents gave one
additional phase error per mask. At 512 donors it helped dense markers
under growth (−1.42%) and hurt at constant size (+3.23%). In the new
short constant-size panels the damage was larger (+5.63%). Duplicating
the tip allele instead changed dense error by less than 0.4% in each
short 2,048-donor cohort. The history and span dependence calls for
a model of how likely a private mutation is to be shared with a target.

### Fresh 2 Mb test of the singleton explanation

The contrast between the short and long windows prompted a further
four recent-growth panels (801–804). This time we applied the same
singleton correction to both true and inferred genealogies.

| Mask | Genealogy | RMSE | Corrected RMSE | Singleton SSE | Other SSE | Switches |
|---|---|---:|---:|---:|---:|---:|
| Dense | True | .03343 | .03212 | 97.77 | 399.68 | 7 |
| Dense | Inferred | .03486 | .03301 | 121.76 | 419.44 | 9 |
| Sparse | True | .05838 | .05766 | 101.44 | 1,466.03 | 14 |
| Sparse | Inferred | .05977 | .05871 | 125.77 | 1,517.38 | 16 |

The persistent parent also improved inferred dosage on all four panels
(.03314 dense and .05868 sparse), with 9 and 17 switches respectively.
The singleton correction alone reduced inferred dense RMSE by 5.32%
and sparse RMSE by 1.77%.

Singleton sites accounted for **23.99 of the 43.75 additional dense
squared-error units (55%)** and 24.34 of 75.69 sparse units (32%).
The correction improved both genealogies. Applied symmetrically it
reduced the dense excess from 43.75 to 25.91 units, removing 41% of
the gap. The correction affects only dosage at untyped sites. It cannot
change a phase decision. Comparing corrected inference with uncorrected
truth would overstate what was learned about the inference penalty.

A useful next model would estimate the chance that the copied segment
and the target share a mutation on the terminal branch. The marker
evidence for a long shared haplotype and the distribution of coalescence
times are candidates for conditioning that probability. Evaluate on new
panels with both histories, especially with lengths held constant.
The fixed factor and the artificial parents should remain controls.

## Protocol and reproduction

These are exploratory comparisons. All target calls are unphased.
The donor-only matching pipeline uses tsinfer bd4086e, the physical-map
settings of the [breakpoint study](BREAKPOINTS.md) and no breakpoint
resolution. The rank-four tsls hierarchy uses the same hazard and
mismatch settings across treatments within each mask. All scored
genealogies are checked against the original donor genotypes. Mutation
placement and the hidden genealogical information available to the
solver can differ even when those genotypes agree.

| Seeds | Donors | Span | Held-out diploids per panel | History |
|---|---:|---:|---:|---|
| 201–206 | 2,048 | 2 Mb | 8 | Growth, reused |
| 401–404 | 20,000 | 100 kb | 8 | Growth |
| 501–524 | 512 | 500 kb | 16 | 12 growth, 12 constant |
| 601–624 | 128 | 250 kb | 24 | 12 growth, 12 constant |
| 701–712 | 2,048 | 250 kb | 8 | 6 growth, 6 constant |
| 801–804 | 2,048 | 2 Mb | 8 | Growth |

Growth is a 100-fold increase over 200 generations from 10,000.
Constant size is 10,000. Recombination is 1e-8 per base per generation
and binary mutation is 1.25e-8. Score donor-segregating sites and type
every fourth, twelfth or twentieth common variant (minor frequency at
least 5%) for dense, sparse and thin respectively. The 128-donor panels
use only thin markers. Others use both nested masks. The 512-donor
subset for projection, rotations and unary placement is every odd seed,
six per history. The 20,000- and 2,048-donor panels use the standard
coalescing segments simulation. No rice data enter this study.

Intervals resample whole panels 10,000 times within history, pairing
methods and pooling squared errors before taking square roots. The
reported intervals are pointwise. Four or six panels give limited
information about uncertainty. Comparisons across cohorts also change
the realised variant spectrum. These panels cannot isolate sequence
length from the particular sampled genealogies.

Use the [two environments](BREAKPOINTS.md#reproduction-and-data) with
an isolated compiled checkout of tsls at 7ce0fff and the earlier
`work/joint/breakpoints/large` matches (201–206). Run
`scripts/joint_loss_run.sh` from the repository root. It regenerates
the simulations, predictions and tables. The completed runs used
separate workers on disjoint panels and treatments. The script runs
them serially. For 201–206 the original singleton control reused the
stored dosages after checking their squared errors. The script now
computes it directly with the baseline prediction.

* [Per-panel scores](results/joint/loss-panels.csv) and [paired summaries](results/joint/loss-summary.csv) give the reference for each contrast. Relative changes are fractions. Brier score uses posterior probability of equal orientation.
* [Projected clades](results/joint/loss-clades.csv) use span-weighted nontrivial descendant sets. [Dosage strata](results/joint/loss-dosage.csv) classify the two target attachments, giving priority to a missing clade.
* [Phase strata](results/joint/loss-phase.csv) use gap bins 0–3 with boundaries at 10, 30 and 60 kb. [Singleton contributions](results/joint/loss-singleton.csv) separate the two terms in the new 2,048-donor panels.
