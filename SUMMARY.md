# What we know about ARG-based imputation and phasing

**The strongest evidence supports using the genealogy to choose where to
switch donors.** Whether ancestral nodes should also donate alleles remains
open. Joint inference beat tuned Beagle on simulated truth. We have yet to
show that advantage across the rice chromosome arms.

## Joint inference against known truth

The diploid model follows two Li–Stephens copying paths and sums over
compatible phases at heterozygotes. Each path can switch globally or within
a subtree containing its current donor. This favours related donors without
requiring calibrated node times.

The [frozen comparison](diploid/JOINT.md) used 90 simulated human-like
panels, 128 donor haplotypes, 12 held-out diploids and two marker densities.
Lower values are better.

| Method | Hidden dosage RMSE | Phase switch rate |
|---|---:|---:|
| Tuned Beagle 5.5 | .173736 | 2.013% |
| Global sample copying | .165243 | 1.598% |
| Hierarchical copying, all nodes of the true ARG | .164904 | 1.568% |
| Hierarchical copying, all nodes of the inferred ARG | .166544 | 1.636% |

The true-ARG model reduced RMSE by **5.08%** versus Beagle and made 191
fewer switches over 42,919 links. Most of the phasing gain came at low
marker density. The advantage over tuned sample copying was inconclusive.

[Matched follow-up experiments](diploid/FOLLOWUP.md) isolated the effect of
topology. With only samples eligible, subtree switches reduced RMSE by
0.68% on true trees and 0.48% on inferred trees relative to uniform
switching. Adding ancestral donors had an uncertain effect on true trees
and increased RMSE by 1.09% on inferred trees.

## How well does this transfer to rice?

* **Real arrays.** [Averaging over paths](REPORT.md) gave better dosages
  than choosing one Viterbi path in both chromosome 2 intervals. Later
  arm studies exposed WGS calls only at matching array markers, avoiding array–WGS
  measurement discrepancies.
* **Phased targets.** On three transfer arms in the same 50 accessions,
  [nearby marker votes](results/weights/README.md) achieved .081057 RMSE
  versus .082259 for tuned phased Beagle. [Local clade switching](results/lineage/README.md)
  achieved .081769, statistically compatible with Beagle.
* **Unphased targets.** [Full-panel hierarchy](diploid/JOINT.md#real-rice-args)
  edged Beagle on one target on chromosome 3 right (.15798 vs .16131).
  The [four-arm sweep](diploid/INHERITANCE.md#full-rice-sweep) used a
  different transition and at most 24 locally selected leaves. It trailed
  Beagle (.094122 vs .083265) across 50 targets. Widening the panel helped
  on six targets. The sweep cannot isolate the cost of ARG inference.
  Rice switch counts measure disagreement with stored WGS phase.

## Where does accuracy go?

[Topology experiments](diploid/INFERENCE.md) found that collapsing older
nodes hurt more than collapsing recent ones at 512 donors. Retaining unary
ancestry helped on simulated trees, but keeping raw tsinfer unary nodes
did not. [Sharing breakpoints](diploid/BREAKPOINTS.md) reduced tree count
by 14.2% and worsened dosage on all six large panels.

Singletons accounted for 55% of excess squared error on four dense 2 Mb
growth panels. [Correcting mutation placement](diploid/TERMINAL.md)
recovered little. [Modelling uncertain inheritance](diploid/INHERITANCE.md)
roughly halved singleton squared error in long growth simulations, yet
improved overall rice RMSE by only 0.027% and added 33 phase disagreements.
Keep ordinary copying.

## Current direction

[tsls #45](https://github.com/tskit-dev/tsls/pull/45) merged the low-rank
diploid solver. [Hierarchical transitions](https://github.com/tskit-dev/tsls/pull/47)
are under development. The [evaluation plan](https://github.com/jeromekelleher/rice-arg-prototype/pull/21)
prioritises reproducing the simulation results and measuring donor selection
separately from [tree compression](diploid/TREE.md), which can share
calculations while preserving donor differences.
