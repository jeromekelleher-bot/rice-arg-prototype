# Joint phasing and imputation on an ARG

**Decision.** Can a pair of copying paths on the donor ARG beat tuned
Beagle on hidden dosage while recovering phase at least comparably well?
Make that decision on new simulations with known genealogy and known
phase. Measure the cost of inferring the ARG separately. A small rice
deficit is acceptable. Rice will neither select the model nor veto a
simulation success.

This is a proposed protocol. Commit the final margins, settings, seeds
and analysis code before generating confirmation data.

## Starting point

[PR #19](https://github.com/jeromekelleher/rice-arg-prototype/pull/19)
merged at e633bc3. Its [confirmation](https://github.com/jeromekelleher/rice-arg-prototype/blob/e633bc3/results/allnodes/README.md)
gave upstream `conserving` a dosage RMSE ratio of 0.99522 to tuned
Beagle on 90 simulated true ARGs. Inference raised its RMSE by 0.83%.
The targets were phased. Grandparent and hierarchical moves were
promising secondary comparisons. The study could not isolate an
advantage of ancestors over matched sample-only copying.

Our [unphased pilot](KNOWN.md) found a 1.4% RMSE improvement from
adding ancestors to adaptive sample copying on small growth panels.
Its simple continuous transitions, masks and Beagle calibration differ
from #19. Neither result answers the joint question.

Keep the experiments in rice-arg-prototype. Before implementation,
rebase the phasing work on upstream main containing #19, or start from
main if both PRs have merged. Preserve the published phased results.
Use a separate work/joint cache and diploid/results/joint outputs.
Leave tsls unchanged until the model and compression evidence support
a production proposal.

## 1. Define one diploid model with interchangeable haploid transitions

Conditional on the ARG, two exchangeable homologs start independently
and uniformly over active nodes and evolve independently between
observations. Every node incident to an edge is eligible, including
internal nodes and roots. Each carries its local allele inherited down
the tree with recurrent and back mutations applied in order. Hidden
alleles copy directly. At typed sites apply a per-homolog mismatch
probability before conditioning on the unphased genotype.

For a row-stochastic haploid transition T and ordered donor-pair mass A,
predict with Tᵀ A T. If pᵢ is the ALT probability and qᵢ = 1 − pᵢ,
multiply entry (i,j) by

    L₀ qᵢ qⱼ + L₁ (pᵢ qⱼ + qᵢ pⱼ) + L₂ pᵢ pⱼ.

Use one-hot likelihoods for hard calls and ones for missing genotypes.
Sum over both orientations. From the same forward/backward messages
return genotype probabilities, dosage and the probability that ALT is
on the same homolog at consecutive typed heterozygotes. Decode links
at 0.5 and chain them into phased calls up to a global swap. Compare
explicitly with phase-first imputation. Keep query-query coalescence
outside this first model.

**Reference.** Reproduce upstream `conserving` exactly. For each pair
of successive variant sites, a continuously active donor persists with
probability exp(−g Δx), otherwise redraw uniformly at the destination.
A disappearing donor must redraw, even if its ID returns. Track every
intervening tree and hold departed mass until the next site, including
untyped sites. Follow `conserving_step` in scripts/an_tiles.cpp.
With a fixed sample panel this reduces to ordinary Li–Stephens copying.

**Preferred genealogical extension.** Start with hierarchical refresh.
On a fixed marginal tree use

    Q = g (G − I) + ℓ Σᵤ (Pᵤ − I) / c.

G redraws uniformly over all active nodes. Each internal node u defines
a refresh Pᵤ that redraws uniformly inside its subtree for donors in it,
leaving others alone. Choose c to make the mean local departure rate
under uniform donors one, omitting the local term if zero. Two distinct
nodes share more refresh opportunities when they share more ancestral
subtrees. This gives a symmetric, topology-informed kernel with a
global route to every node. Nested projections commute, making exact
propagation attractive for compression. It uses topology alone and
makes no claim to implement a full coalescent transition law.

Use the continuous convention of scripts/an_reference.py here. Split at
every site and breakpoint, apply exp(Q Δx) on the old tree, redistribute
departures uniformly on the new tree, then emit. Keep continuing IDs.
Use ℓ = 0 as the **continuous global control**. It differs from
site-based conserving across boundaries. As a secondary challenger
use #19's grandparent neighbourhood with its actual adjoint. Defer
additional kernels until these comparisons explain what locality buys.

## 2. Establish correctness before fitting

* Adapt scripts/an_reference.py to [general.py](general.py) as a stream
  of forward and adjoint operations. Compose site-to-site conserving
  over a continuity mask. Independently test it against upstream tsls
  on phased queries. For continuous models use the dense exponential
  and boundary matrices as the small-tree oracle.
* Check likelihoods, genotype posteriors and phase links by enumerating
  tiny labelled path pairs. With known phase recover two independent
  haploid runs. With a fixed panel recover the existing diploid solver.
  Test adjoint identities, arbitrary node relabelling, global homolog
  swaps, disappearing and returning nodes, forests, unary chains,
  polytomies, simultaneous events and site-free intervals.
* Require maximum absolute probability differences below 1e−9 between
  exact implementations on these tests. Compare mixtures without
  merges with dense smoothing. Then measure approximation separately
  against exact short windows, especially around ambiguous links.
  Reproduce a phased #19 panel before running an unphased pilot.

## 3. Build the matched experiment

Reuse scripts/an_simulate.py, an_beagle.py and an_confirm.py with new
unphased entry points. Start with #19's 250 kb panmictic, split and
recent-admixture panels, 128 donor haplotypes, 12 held-out diploids and
nested masks of 25 and 100 common markers. Verify pairs against the
simulated individuals. Remove targets before building either reference.
Assert identical donor genotypes and allele orientation on true and
tsinfer trees. Select markers using donors alone.

Write sorted unphased calls (0/1 for either heterozygote orientation)
for targets and retain phased donors. Check reconstructed input
genotypes, sample order and marker positions. Store phased genotypes
and dosages from Beagle and retain full probabilities where available.
Tag caches by phase mode, mask, panel, parameters and code version.
Never reuse the phased VCFs or dosage-only caches for joint scoring.

Run three paired contrasts on identical held-out calls.

| Question | Comparison |
|---|---|
| What does unknown phase cost? | True-phase haploid runs, Beagle phase then haploid ARG-LS, joint ARG-LS, joint Beagle |
| What does the genealogy add? | Matched sample-only, conserving, continuous global and hierarchy, plus grandparent as a secondary comparison |
| What does reconstruction cost? | True versus inferred ARG with identical donor genotypes, masks, map, rates and approximation settings |

Include separately calibrated sample-only controls alongside matched
rates. A win over Beagle alone cannot establish a benefit from ancestors.
Report internal-node posterior mass, forced redraws and local versus
global moves to detect a fit that effectively ignores the genealogy.

## 4. Calibrate, freeze and confirm

1. Use #19 replicates 0–9 per design for training, 10–39 for development
   and diagnostics. Treat 40–69 as previously studied. Start with the
   phased conserving rates (multipliers 1 and 4, mismatch 0.0005) and
   the local grids from #19. Retune on unphased training data. Include
   default Beagle 5.5 and its short-panel search from #19, with the
   same genetic map and paired masks. Report the default too.
2. Select one setting per density across designs for each method.
   Minimise pooled hidden squared error subject to the phase criterion
   below, using the lowest-RMSE tuned Beagle setting as comparator.
   Report the best phase setting separately. Prefer hierarchy if it
   meets the phase criterion and improves on continuous global and
   conserving on development panels. Otherwise carry conserving.
   Freeze a single primary family across both densities and keep the
   other contrasts secondary. Record the choice even if the fitted
   local rate is zero.
3. Before confirmation, estimate phase precision using whole development
   panels. Plan at least 30 **fresh** independent panels per design
   with disjoint ancestry, mutation and masking seeds. Increase the
   fixed count before generation if phase precision requires it. Commit
   a seed manifest and frozen settings for both methods. Evaluate once.
4. Pool hidden dosage squared error and typed heterozygote link errors.
   Compute paired 95% intervals using 10,000 panel bootstrap draws
   stratified by design. Keep all targets, both masks and both ARGs
   together. Report counts, per-design and per-density results, panel
   wins, allele-frequency strata, phase calibration and genotype Brier
   scores. Targets with fewer than two heterozygotes contribute dosage
   but no phase links. A lack of informative phase errors is inconclusive.

**Proposed primary decision.** Require the upper paired 95% bound for
true-ARG RMSE divided by tuned unphased Beagle RMSE to be below 1.
Also require the upper bound for excess switch error to be below
0.5 percentage points (five extra switches per 1,000 links). Report superiority on both only if the switch
difference interval is below zero. If either comparison is unresolved,
report that uncertainty. Do not select a different winner on confirmation.

Repeat the frozen comparison on independent 2 Mb growth simulations
from [known.py](known.py) with 128 and 2,048 donors and both marker
densities as a stress test. Longer segments and sparse markers help
expose phase errors that were rare in the constant-size pilot. Keep
these results separate from the primary cohort.

## 5. Make the model practical

Start compression work alongside the small reference. Before freezing
settings, quantify the numerical cost of each approximation.

* Expose batched haploid forward and adjoint operations from
  scripts/an_tiles.cpp. Carry the factors of [adaptive.py](adaptive.py)
  through the same tree updates. Preserve pending departure mass,
  component scales and residuals under changes in rank. Use
  [overlay.py](overlay.py) for mutation-aware contractions and
  [checkpoint replay](TREE.md) for bounded storage. Avoid dense donor
  pairs, carrier lists and phased path enumeration at scale.
* Compare exact short windows, rank 2/4/8/16 and adaptive budgets.
  Log rank distributions, forced merges, dosage and link changes,
  and worst posterior errors. Local merge bounds do not bound smoothed
  error. Increase rank until numerical shifts are small relative to
  the paired model differences. Freeze the selected model’s
  approximation alongside its biological parameters.
* Progress from 2K to 100K rice windows and then a full chromosome arm
  with unphased inputs. Measure end-to-end wall time, peak RSS, records
  per vector, shared partition size and checkpoint costs against active
  nodes, trees and markers. Score rice dosage and switch errors per
  target and pooled, including sensitivity to the highly heterozygous
  target. Use paired true/inferred simulations to contextualise any
  deficit. Rice alone cannot identify its cause.

**First deliverable.** One reproducible unphased panel per design at both
densities with conserving, sample-only and Beagle results, paired true
and inferred runs, exact-window checks and a table of phase links and
hidden calls. Add hierarchy next. Publish the frozen protocol and paired
panel-level scores before considering a tsls implementation.
