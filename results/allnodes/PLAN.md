# Can ARG-LS match Beagle while retaining ancestral copying?

Research plan agreed on 15 December 2026. Work in a separate rice worktree on branch
`all-node-transitions` from upstream/main (89f831d). The phased rice benchmark
and the 1% relative dosage RMSE margin drive the decision. Investigate both existing
and genealogical ARG-LS even if an existing model meets the criterion. Use every
marginal tree from the outset.

## 1. Objective

Retain every active node as a copying state, including ancestral haplotypes. Prefer
transition laws determined by the genealogy with few interpretable parameters.
Work on tree topology and mutations directly. Avoid preselection, arbitrary
clade-size thresholds and explicit carrier lists. Keep sample-only copying as
a scientific control and fallback. Separate poor calibration, disappearance of
ancestors, uniform recombination, intrinsic effects of ancestral copying and
inaccuracy of the inferred ARG.

## 2. Establish what limits existing ARG-LS

### A. Calibration

Start with unmodified upstream tsls (4c3aed6). Compare all_nodes, tree_nodes and
conserving on original donor-only ARGs. Verify equivalence of all_nodes and
tree_nodes at matched per-destination switch odds r / (N (1 − r)). Use tree_nodes
as the canonical equivalent parameterisation. Distinguish this identity from
comparing constant rates under the two conventions.

Use the NAM map and a matched-total-hazard physical map. Screen rate multipliers
0.03, 0.1, 0.3, 1, 3, 10, 30 and mismatch probabilities 0.001, 0.005, 0.01,
0.02, 0.04, 0.08, 0.12, 0.2. Include the original physical control. Refine near
optima and expand boundary optima. Keep memory changes independent of the model.

### B. What does the model copy?

Measure sample and internal posterior mass, donor time, depth and descendant
counts, mass before departures, lost and forced mass, expected recombinations,
expected donor changes, effective donor number and prediction accuracy conditional
on sample versus ancestral copying. Stratify by distance to observations, allele
frequency, population and local topology. Test for concentration on deep,
short-lived or persistent ancestral lineages and association with errors.

## 3. Genealogical transitions

Use the original emissions and generator Q = g(G − I) + l Qlocal on each marginal
tree. G redraws uniformly among all active nodes. Rates are per unit of genetic
distance. Compare these families.

- A. Parent neighbourhood. L redraws uniformly in the parent's subtree, including
  the parent and current node. Roots use their component. Qlocal = L − I.
- B. GNN-inspired. Ascend to the first strict ancestor with another eligible node
  and draw uniformly among other nodes in that subtree. Also test one further
  branching ancestor, skipping unary levels and stopping at the component root.
  Measure directionality and stationary bias. Use the correct transpose.
- C. Hierarchical refresh. Give every internal node a clock that redraws uniformly
  inside its subtree. Qlocal is the sum of L_u − I for subtree projections that
  act as identity outside the subtree. Exploit nesting and commutation. Use equal
  clocks scaled to unit mean departure under uniform donors. Check unscaled clocks.
- D. Edge diffusion. Use the negative graph Laplacian with equal rates in both
  directions, normalised by mean departure.

Split at **every breakpoint and site**, interpolating the map at actual coordinates.
Propagate along each interval, then move probability through the topology change.
Preserve continuously active identities. For departures compare loss, uniform
global redistribution (initial baseline), and uniform redistribution within the
new subtree of the nearest surviving old ancestor, falling back to global.
Include a continuous global-only control to separate event timing from locality.

## 4. Inference and implementation

1. Build an independent Python reference with dense matrix exponentials, ordered
   products of transitions and boundary matrices, and explicit path enumeration.
   Test forests, polytomies, unary nodes, disappearing and returning donors,
   recurrent mutations, zero distances and missing observations.
2. Build a C++ prototype in rice using tree edge differences, mutation nodes,
   subtree reductions and path sums. Use commuting projections for hierarchical
   refresh and sparse uniformisation with controlled tails for general generators.
   Implement forward and backward separately for asymmetric operators. Bound
   memory by checkpoint replay. Never form dense transition matrices on rice.
   Require absolute posterior agreement within 1e-9 on small examples.
3. Investigate compression in the style of tsls_allele_probabilities. Test
   compressed messages, incremental subtree sums, lazy interval transforms and
   direct mutation lookups. The earlier nine-sum argument assumes a fixed
   partition. Reassess it for changing trees and states. Measure runtime and
   memory against nodes, sites, edge changes and observations.

## 5. Experiments

### Simulation

Use msprime and tsinfer with the same donor genotypes and held-out queries.
Evaluate 30 independent replicates per design (panmixia, split populations,
migration with recent admixture), 128 donor and 24 held-out haplotypes, 250 kb,
recombination 1e-8 and binary mutation 2e-8 per bp. Expose nested sets of 25 and
100 common markers. Separate calibration and evaluation seeds. Compare all-node
uniform and all four genealogical families on true and inferred trees. Include
matched sample controls. Report fixed and separately calibrated comparisons,
posterior donor proximity to queries in the true genealogy and uncertainty across
independent replicates.

### Rice

1. Numerical feasibility on the first 2,000 pilot sites.
2. Screen 10,000 sites in each of two chromosome 2 development intervals.
3. Calibrate on the 100K pilot and distal 100K of chr2 left, first 10 accessions.
4. Validate on the other 40 accessions in both intervals.
5. Freeze the best existing model and best two genealogical models before
   transfer to chr2 right and both chr3 arms, all 50 accessions.
6. Repeat on existing rematched chr2 right and chr3 left references.

Reuse phased masked queries, donor-only trees with original IDs, genetic maps
and Beagle outputs. No query-dependent simplification. Screen g and l of 0.1,
1 and 10 plus global-only, mismatch 0.01, 0.04, 0.08 and 0.12. Refine jointly.
Screen successively while retaining a candidate per family through the 100K
development evaluation. Freeze prior sample-only results including #43.

### Mechanism controls

Match the expected switching probability under uniform copying. Shuffle
neighbourhood-to-allele associations on short intervals while preserving sizes.
Compare directional and symmetric operators, matched and separately tuned sample
versus ancestral copying, and sensitivity to unary node insertion and removal.

## 6. Decision

Pool squared errors over hidden diploid calls before taking the square root.
Divide RMSE by phased Beagle RMSE. Bootstrap 10,000 paired accession resamples,
keeping both phases and all arms together. Report simultaneous intervals for
frozen finalists, genomic block sensitivity, per-accession effects, allele
frequency strata, population, dosage calibration, CPU and peak memory.

- Upper 95% bound below 1.01 meets the target.
- Lower 95% bound above 1.01 fails the target.
- An interval spanning 1.01 is inconclusive.

Prefer the simplest interpretable qualifying all-node model. Recommend
sample-only development only after consistent failure and matched evidence
implicating ancestral copying. Computational limits alone cannot reject a model.

## 7. Deliverables

Open a draft rice PR with derivations, numerical reference, tests, simulations,
rice results, reproducible commands and a tsls design recommendation. Keep #43
as a frozen reference, exclude #42 and treat #44 independently. Defer production
tsls changes until the statistical and computational questions are resolved.
Record results, incomplete experiments and any deviations separately from this plan.

## 8. Additional success criterion agreed during execution

An all-node ARG model that beats phased Beagle in simulations succeeds
even if rice accuracy is poorer. Separate the true-tree test from the
cost of inferring the trees and retain the original rice benchmark as a
distinct practical target. No Beagle simulation scores were available
when defining the comparison below.

Use the same 30 training and 90 held-out replicate panels and both
marker masks above. Tune stock Beagle 5.5 and upstream tsls on the 30
training replicates only. For each density pool training squared error
over all 12 target diploids and all three designs. Freeze one Beagle
setting and one upstream ARG setting per density. Include stock Beagle
defaults, the generating Ne, alternative Ne, error rates and cluster
sizes. Use the true map and phased targets. Report the default separately.
Compare upstream tree_nodes and conserving with matched rate and error
grids. Check all_nodes using its exact matched-odds transformation.
Apply the true-tree winner unchanged to inferred trees and also report
a separately calibrated inferred-tree fit.

The primary contrast is the training-selected upstream model on true
trees divided by training-selected Beagle. Pool hidden dosage squared
errors across both densities and all three designs. Resample replicates
within designs 10,000 times, preserving masks and methods as pairs.
A ratio below one is better and an upper 95% bound below one is evidence
of superiority. Report uncertainty, per-design and density results,
and separately calibrated local and sample-only comparisons. The
existing evaluation simulations have already been examined for model
contrasts, so describe this as an additional analysis.

## 9. Fresh confirmation after expanding the Beagle grid

To avoid reusing panels that informed the short search sensitivity, take
30 new independent replicates per design, IDs 40–69 in the existing seed
schedule. Retain the same pooled primary estimand and paired bootstrap.
Freeze the upstream true-tree winner (conserving, mismatch 0.0005, rate
multipliers 1 and 4) and the expanded stock Beagle winners in
short-training.csv before generating these data. No further tuning on
these panels. Report both marker densities, the frozen inferred contrast
and matched tree_nodes, plus secondary grandparent and hierarchy models
from simulation-settings.csv. Keep the 90 new panels separate.

## 10. Agreed stopping point

After simulation confirmation and the ten-accession 100K comparison,
finish the seven frozen settings on the 40 held-out rice accessions
in both development intervals. Defer transfer and rematching. The
22 completed baseline transfer batches remain unscored. Retain the
original transfer protocol for possible later use. Report pointwise
and family-wise intervals for validation and identify the two local
settings that would carry forward. Selection on validation makes a
future independent transfer test important for a deployment decision.

## 11. Final scope

Stop further rice validation to release the VM for phasing. Report the
fully paired results available at that point. Upstream conserving covers
both intervals and the parent and GNN models cover the pilot. Exclude
incomplete batches. No transfer finalists were selected. Retain the
simulation comparison as the main decision and the paired inference
penalty as a benchmark for work on better reference genealogies.
