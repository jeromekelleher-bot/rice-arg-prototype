# How close is tsls to practical joint imputation and phasing?

**We can impute phased rice accurately and beat tuned Beagle on joint
imputation and phasing in simulations. We have yet to do both on unphased
rice at cohort scale.** The most promising way to close that gap is to
retain more useful donors while sharing the work of updating them.

| Question | Strongest evidence | Implication for tsls |
|---|---|---|
| Can we impute when phase is supplied? | On three rice arms, local donor weights gave 1.46% lower dosage RMSE than phased Beagle. A clade model came within the prespecified 1% margin. | Use these as accuracy and cost benchmarks for phased inputs. |
| Can we infer phase as well? | On 90 simulated panels, tuned sample copying reduced switch error from 2.013% to 1.598% and dosage RMSE from 0.173736 to 0.165243 versus tuned Beagle. | Keep the low-rank diploid solver and a well-tuned sample control. |
| Can we afford enough donors? | A cheap 24-leaf approximation trailed unphased Beagle by 13% in RMSE across four rice arms. A full-panel prototype beat it on one difficult target at substantial cost. | Measure the accuracy lost to donor restriction before spending more on transitions. |

RMSE measures error in predicted alternate allele copies per hidden diploid
genotype, pooled over calls. A phase switch is a wrong relative orientation
between consecutive typed heterozygotes. Lower is better for both. Only
simulations give known phase here. Rice comparisons measure disagreement
with stored whole-genome sequence (WGS) phase. Compare methods within each
experiment because the targets, masks and available flanking data vary.

## From real arrays to a controlled rice benchmark

The [first experiment](REPORT.md) matched 50 real HDRA arrays to WGS on
two short chromosome 2 intervals. Averaging over copying paths and possible
phases gave dosage RMSE **0.0559 and 0.0995**, against **0.0668 and 0.0976**
for Beagle. The first advantage did not replicate clearly in the second
interval. The trees had been inferred with the targets before their tips
were removed. Array and WGS calls agreed only 96–97% at shared markers.
On 96 other targets, Beagle led on clean pseudo-arrays and tsls led after
adding simulated assay errors.

Threading all 1,568 arrays into the genealogy showed why it helps to keep
posterior probabilities alongside the tree. On the primary interval, hard
genotype RMSE fell from 0.0807 with sequential Viterbi paths to 0.0638
with posterior-guided paths and 0.0589 with posterior genotype calls.
Sampled trees often disagreed on the parent even when they agreed on the
allele. Recomputing probabilities against the WGS donors helped more than
borrowing missing calls from later arrays. Stronger dependence between
homologs improved aggregate calibration while undercalling heterozygotes.

For the [four-arm study](results/rice-arms/README.md) we rebuilt
[donor-only genealogies](INFERENCE.md) on chromosomes 2 and 3. We excluded
the 50 array pairs and 50 other test accessions before inference, leaving
37,870 reference haplotypes. For the latter 50 we exposed WGS calls at
81,242 matching array sites and hid 5,057,116 sites per accession. This
isolates copying accuracy from assay discrepancies. It leaves the actual
array pairs available for a separate test on these trees.

## With phase supplied, donor choice closed the gap

Original tsls lost to phased Beagle on every arm (pooled 0.086875 vs
0.083456). Changing recombination maps during ancestor and sample matching
gave little return. Rematching samples took another 5.6–6.2 hours per arm
and moved pooled RMSE to 0.086867.

The [100K pilot controls](results/pilot-100k/gap/README.md) explained why.
Removing ancestral donors barely changed tsls (0.073137 to 0.073082).
Forcing Beagle to use every donor as a fixed state raised its error from
0.069951 to 0.073061, erasing 98% of its lead. Randomly thinning the
panel did worse. Selecting local matches and recalibrating switching and
mismatch together closed the pilot gap.

Two approaches transferred beyond the chromosome 2 left development arm.
These are new regions in the same accessions, covering 205 million hidden
calls. Neither method had to infer target phase.

| Phased method | Three-arm RMSE | How it chooses donors |
|---|---:|---|
| Original tsls | 0.085647 | Uniform over active tree nodes |
| Tuned uniform samples | 0.083644 | Uniform over reference haplotypes |
| Tuned Beagle 5.5 | 0.082259 | Local haplotype matches |
| [Two-scale copying](results/lineage/README.md) | 0.081769 | Switch globally or within a clade of up to 128 samples |
| [Nearby votes](results/weights/README.md) | 0.081057 | Weight samples by repeated matches in nearby marker windows |

**Nearby votes gave the best dosage predictions.** Each 64-marker window
nominated 12 haplotypes. Pooling 110 windows let a good donor keep copying
after its last vote. [Forcing paths into preferred subtrees](results/pilot-100k/subtrees/README.md)
worked poorly. Expanding matches into clades or pooling over the entire
arm also lost accuracy. Nearby votes beat Beagle on 34/50 accessions
(paired RMSE reduction 0.001202, 95% interval 0.000599–0.001867).
Beagle retained slightly higher concordance after rounding dosages.

**Two-scale copying was cheaper in native checks.** It reuses clades
across queries. Its RMSE ratio to Beagle was 0.9940 (0.9867–1.0023).
[Shuffling clades](results/lineage/DEVELOPMENT.md) hurt, and five nested
cuts cost more without improving accuracy. [Native arm checks](results/lineage/native.csv)
took 13–21 median CPU seconds per haplotype after setup, with peak memory
up to 12.1 GiB during panel construction. Weighted native checks took
70–126 CPU seconds per haplotype. These were separate validation runs.
The cohort-wide weighted scores used an equivalent sample-only calculation.

### What the genealogy contributes

[Population structure](results/paths/POPULATION.md) motivated local
switches, but using them in [Viterbi sample matching](results/paths/README.md)
changed paths without improving masked prediction. Choosing the most
central donor among [equally optimal alternatives](results/paths/TIES.md)
cut hidden allele errors by 5.8–12% on six checks at 3.8% extra pilot CPU
cost. That tests sample placement. It provides no ground truth for
breakpoints or diploid phase.

The [phased all-node study](results/allnodes/README.md) tested what
happens when ancestral donors disappear, and explored parent, grandparent,
neighbour, diffusion and hierarchical moves. Redistributing departing
probability mass helped. On 90 fresh simulated genealogies the existing
conserving model narrowly beat tuned Beagle (0.154616 vs 0.155359).
Matched sample copying scored 0.154704. Inferring the genealogy raised
conserving RMSE to 0.155900, enough to erase its lead. Parent and neighbour
moves improved on conserving in the held-out rice pilot, but neither
established the 1% margin and the wider comparison was deferred.

## Joint inference works well even with sample donors alone

The [diploid solver](diploid/METHOD.md) follows two copying paths and
sums over the orientations of heterozygotes. A dense table over all pairs of 37,870
donor haplotypes would take 10.69 GiB per message.
Instead, each component holds two haploid vectors. Merging older phase
alternatives keeps the component count (rank) small. Rank two needs only
1.16 MiB per oriented message, though checkpoints and inputs still cost
several GiB. This approach landed in [tsls #45](https://github.com/tskit-dev/tsls/pull/45).

[Small exact comparisons](diploid/README.md) favoured merging over keeping
only the most probable phase histories. On eight human chromosome 22
targets, rank four improved dosage over default Beagle but had slightly
more phase disagreements. [Early simulations](diploid/KNOWN.md) also
showed a limit. With recent growth, sparse markers and 2,048 donors,
Beagle won on dosage in all six replicates. The result reversed with
128 donors. Later experiments calibrated separately by marker density.

The [frozen joint comparison](diploid/JOINT.md) used 90 new 250 kb
panels spanning three demographic histories, 128 donors, 12 held-out
diploids and masks of 25 and 100 markers. Beagle was tuned for dosage.
The [native replay](diploid/HIERARCHY.md) reproduced the research solver
on the same seeds. It supplies the matched costs below.

| Unphased input | Dosage RMSE | Switches / 42,919 | Median solve wall time |
|---|---:|---:|---:|
| Tuned Beagle | 0.173736 | 864 | — |
| Tuned global sample copying | 0.165243 | 686 | — |
| True genealogy, hierarchical | 0.164904 | 673 | 83 ms |
| Inferred genealogy, conserving | 0.167217 | 693 | 41 ms |
| Inferred genealogy, continuous global | 0.167220 | 695 | 50 ms |
| Inferred genealogy, hierarchical | 0.166544 | 702 | 83 ms |

The true-tree model beat Beagle by **5.08% in RMSE and 191 switches**.
Most phase improvement came at 25 markers (5.25% vs 7.55% switch error).
At 100 markers the rates were 0.739% and 0.765%. Fixing Beagle phase
before imputation gave 0.174003 RMSE, versus 0.155397 with true phase.
Joint inference recovered part of that loss. The overall advantage of
true-tree hierarchy over tuned sample copying was inconclusive.

[Matched comparisons](diploid/FOLLOWUP.md) separated two effects.
Allowing switches within subtrees while copying only samples reduced
RMSE by 0.68% on true trees and 0.48% on inferred trees. Adding ancestral
donors had uncertain benefit on true trees and raised inferred-tree RMSE
by 1.09%. In the all-node replay, hierarchy improved inferred-tree RMSE
by 0.4% over continuous global at 66% more solve time, with no clear
phase gain. It also improved dosage in all 13 longer simulation settings,
with mixed phase results. **The team decided against integrating
[hierarchical refresh](diploid/HIERARCHY.md) into tsls.**

## Why better simulated trees did not translate reliably

The clearest case for copying ancestors came from six dense 2 Mb growth
simulations with 2,048 donors. Adding ancestors improved RMSE by 4.29%
on true trees and worsened it by 0.86% after inference. On sparse inferred
panels it helped, with much of the gain dependent on one seed. Several
experiments tried to recover the dense advantage.

* [Sharing compatible breakpoints](diploid/BREAKPOINTS.md) reduced tree
  count by 14.2% and worsened dosage on all six large panels. Moving
  breakpoints within marker gaps explained little.
* [Topology interventions](diploid/INFERENCE.md) implicated missing local
  clades more than changes of node identity across trees. Collapsing older
  nodes hurt more than collapsing recent ones at 512 donors. Retaining
  unary ancestry helped in simulation, but retaining raw tsinfer unary
  nodes did not. Phase errors clustered where a target changed which
  donor lineage it joined first.
* Singletons accounted for 55% of excess squared error on four dense
  growth panels. [Correcting mutation placement](diploid/TERMINAL.md)
  recovered little. [Modelling uncertain inheritance](diploid/INHERITANCE.md)
  roughly halved singleton squared error in long growth simulations,
  sometimes hurt under other histories, and improved overall rice RMSE
  by only 0.027% while adding 33 phase disagreements. The recommendation
  was to keep ordinary copying.

## What fits the compute budget on unphased rice?

Three different ways of saving work have different consequences.

1. **Merge phase histories.** On the frozen true-tree simulations, ranks
   two, four and eight gave RMSE 0.165425, 0.164904 and 0.164586.
   [Adaptive merging](diploid/ADAPTIVE.md) prioritises similar components.
   At a cap of four it [approached rank eight](diploid/FOLLOWUP.md)
   on dosage, with no clear switch improvement. Its local error budget
   cannot guarantee final posterior accuracy.
2. **Share calculations across donors.** On eight chromosome 3 right
   targets, [grouping identical updates](diploid/TREE.md) cut mean time
   from 40.84 to 19.12 seconds per diploid using the tree, or 17.11 using
   marker haplotypes alone. Both preserved uniform rank-two predictions
   to numerical precision (0.08580 RMSE vs 0.08345 for Beagle). Replacing
   donors by group means took as little as 2.87 seconds but changed
   posteriors substantially. Adding flanking markers helped.
3. **Restrict donors.** Selecting a small panel from unphased markers
   changes both available donors and their genealogy. This makes a
   cohort run affordable, but potentially removes the best copying paths.

### How much did restricting donors cost?

On [two matched 10,000-site windows](diploid/HIERARCHY.md#donor-restriction-versus-transition)
with eight targets, widening the panel mattered much more than changing
the transition. The rank-four runs used identical boundaries and masks.

| Maximum donor haplotypes | Conserving RMSE | Hierarchical RMSE |
|---:|---:|---:|
| 24 | 0.084628 | 0.084656 |
| 96 | 0.082344 | 0.082424 |
| 37,870 | 0.081148 | 0.080989 |

Restricting hierarchy to 24 donors cost 0.003667 RMSE, over 20 times
the 0.000159 gain from hierarchy on the full panel. The effect varied
by target. A [six-target arm check](diploid/INHERITANCE.md#full-rice-sweep)
also improved with 96 leaves but remained behind Beagle.

The [four-arm comparison](diploid/HIERARCHY.md#matched-projected-arms)
covered all 50 targets and 252,855,800 hidden calls. All tsls runs used
the same projected panels of up to 24 leaves. Beagle had the full reference.

| Method | RMSE | WGS phase disagreements / 40,848 | Total solve CPU for 200 runs |
|---|---:|---:|---:|
| Conserving | 0.094122 | 10,935 | 230 s |
| Continuous global | 0.094123 | 10,988 | 313 s |
| Hierarchical | 0.094142 | 10,947 | 450 s |
| Unphased Beagle | 0.083265 | 9,405 | Cached |

Peak worker memory was 854 MiB. The gap persisted after excluding
target 3, who contributed 12,732 links. About a quarter of link
probabilities were tied at 0.5. Changing allele encoding flipped 2,165
conserving decisions at numerical ties. Charging half an error per tie
put all three tsls rates between 27.78% and 27.81%. The small differences
between them give little basis for choosing a transition.

### Can we keep the full panel?

On [chromosome 3 right, target 3](diploid/HIERARCHY.md#full-chromosome-arm),
full-panel rank four reduced hierarchical RMSE from 0.172868 to 0.157349
and disagreements from 1,025 to 783. Beagle scored 0.161307 and 880.
Rank two gave 0.157979 and the same 783 disagreements in **682 seconds
and 7,366 MiB**, versus **2,034 seconds and 8,149 MiB** at rank four.
This is one unusually heterozygous target. There is no full-panel global
control on the whole arm.

Those timings used a historical C++ solver that shared calculations over
blocks of events. Its rank-two CPU time implies roughly **38 CPU hours**
for 200 similar solves of one model. The C implementation tested in the
latest study lacks that optimisation. Extrapolating its 2,000-site runs
gives **2.5–4.4 CPU hours per target per arm**. These are planning
estimates on shared hardware, excluding reference preparation. Cached
Beagle scores provide no matched speed comparison.

## What to test next

Start with tuned sample copying and conserving at rank two. Compare wider
unphased donor panels with full-panel predictions on matched windows,
keeping flanks, map, emissions and masks fixed. Test whether sharing
updates can preserve those predictions cheaply. Use rank four to check
approximation error on difficult targets. Report preparation, solve CPU,
wall time and peak memory separately.

The decisive test is to take the affordable settings across all four
arms and 50 targets against tuned unphased Beagle. Report dosage, phase
disagreement with tie sensitivity, and results with and without target 3.
Use simulations to check true switch error and the reserved array pairs
to measure assay effects. Until then, the full-panel result establishes
feasibility for one target and the cohort result quantifies the cost of
the current shortcut.
