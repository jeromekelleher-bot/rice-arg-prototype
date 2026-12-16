# Implement hierarchical ARG transitions on tsls PR 45

## Assignment

Extend the reusable diploid C solver in [tsls #45](https://github.com/tskit-dev/tsls/pull/45)
with continuous hierarchical refresh. Reproduce the [research model](JOINT.md)
on the full donor ARG, measure its incremental accuracy over global refresh,
and establish whether compressed inference is feasible on rice chromosome
arms. Simulation against known truth determines statistical success. Rice is
a transfer and scalability check. Keep ordinary copying emissions. Leave
[terminal inheritance](INHERITANCE.md), dating and tsinfer changes out of scope.

### Start here

1. Read the VM and repository instructions. Fetch upstream and inspect #45
   before branching. The reviewed starting point is
   [672a85a](https://github.com/tskit-dev/tsls/commit/672a85a0185386b3a9aac1eefc7d1244d3bdfb43)
   on the bot fork's joint-arg-ls branch. If it moved, inspect the delta
   and record the actual base. If merged, use the landed version. Use a
   separate tsls worktree and a new branch. Leave #45 and #46 untouched.
2. Keep the production C, bindings, reference tests, docs and changelog in
   tsls. Put experiment drivers and results on a new rice-arg-prototype
   branch from upstream main. Push incremental commits to origin and open
   draft PRs per VM instructions. If #45 remains fork-only, target upstream
   main and link the incremental compare from the recorded parent SHA.
3. Build #45 and run its baseline tests first. The historical #45 description
   and scripts/joint_native.py refer to a different API. The current head
   has a C solver in lib/hmm.c and no hierarchy. Use scripts/an_reference.py
   (dense generator), scripts/joint_model.py and scripts/joint.cpp (research
   solver), tests/test_joint.py and historical tsls 7ce0fff lib/joint.cpp
   as independent checks. Preserve frozen results and use a separate output
   directory keyed by commit and configuration.

## Transition contract

Let H(x) be cumulative per-homolog hazard, linearly interpolated in genomic
coordinates. For an uninterrupted interval [a,b), set d = H(b) − H(a).
Let f in [0,1] be the fraction allocated to local refresh. On this tree
use the N nodes incident to an edge, including ancestors and roots. Exclude
isolated samples. For each node u, Sᵤ includes u and all active descendants,
with size mᵤ. U averages over all N nodes. Pᵤ averages within Sᵤ and leaves
other entries unchanged. Define

    D = Σᵤ (mᵤ − 1)
    Q = (1 − f)(U − I) + f N/D Σᵤ (Pᵤ − I)
    T = exp(d Q)

Omit the local term if D is zero. Reject a donor-free interval traversed
between observations with a clear error. D/N normalises the local mean
departure under uniform copying. Each subtree clock can redraw the current
donor. Nested or disjoint averaging projections commute on a fixed forest.
No calibrated times or per-edge branch lengths enter this law.

**Event order matters.** Start uniformly on the tree at the first site.
Advance along every intervening marginal tree, even without markers.
Apply the interval kernel on the left tree, then process all edge removals
and insertions at that coordinate together. Keep the mass of continuing
node IDs even if reparented. Spread the total mass of departed IDs uniformly
over all right-hand active nodes, including new ones. A returning donor
cannot recover mass lost at an earlier boundary. Emit a site at a breakpoint
on the right tree. Zero map distance still requires boundary processing.

In reverse order use the boundary adjoint first. Continuing left donors
take their right values and departed left donors take the mean across all
right donors. Then apply the symmetric interval kernel on the left tree.
Verify the dot-product identity across a whole sequence of boundaries.
With row-stochastic haploid T and pair mass A, forward prediction is
Tᵀ A T. Apply the haploid operator independently to each factor. Retain
#45's emission, phase ordering, rank merging, posterior and checkpoint
semantics. Continuous global refresh (f = 0) is an essential control.
It can differ from #45 conserving across changing donor sets.

## Implementation milestones

### 1. Lock down semantics with an independent oracle

Build tiny explicit matrices in Python using scipy.linalg.expm and rectangular
boundary matrices. Compare with the research generator before implementing
the fast operator. Compose exact dense diploid forward/backward and compare
genotype probabilities, dosage, adjacent phase probabilities and log likelihood.
Use exact cases within the rank cap, then compare longer inputs with the
same rank reduction as #45. Check how the historical solver reports missing
site likelihood constants before attributing any differences to transitions.
Record a minimal failing fixture for any discrepancy.

### 2. Add an opt-in C path

Consider `model="hierarchy"` with explicit map positions, cumulative
hazards and local fraction. Review the signature against the current
Diploid.run and convenience wrapper. Prefer a separate map entry point if
necessary to prevent ambiguity with #45's per-site recombination probabilities.
Never infer breakpoint hazards from a vector of probabilities silently.
Require finite increasing map positions, finite nondecreasing hazards,
coverage of the scored span and a finite fraction in [0,1]. Document units,
per-homolog scaling, first-site convention and examples. Keep existing
models, defaults and C calls compatible. Update the invalid-model test
that currently uses "hierarchy".

In lib/hmm.c inspect diploid_move, diploid_transition, diploid_snapshot and
the forward replay loop. Separate positioning without transport from stepping
with transport. Reuse tree diffs, batch endpoint membership changes and
avoid touching every ID ever allocated for each interval. Ensure replay
restores the correct tree, map cursor and active rows at each checkpoint.
Check scratch storage against the largest intermediate tree, including
trees without sites. Wire through lib/tsls.h, _tslsmodule.c and
tsls/matching.py. Rebuild the extension explicitly after C edits.

First implement an uncompressed linear pass over live nodes, batching the
2 × rank lanes. In postorder compute subtree sizes and sums of the original
lane values, including internal donors. In preorder propagate a scalar
survival and lane-wise additive shift from each root. For input x initialise
each root with

    a = exp(−(1−f)d)
    shift = (1−a) mean(x)
    b = exp(−f d N/D)   if D > 0, otherwise 1

At each nontrivial subtree add a(1−b) times its original mean to shift,
then multiply a by b. Output a xᵤ + shift and pass both updated values to
each child by value. Use expm1 for small redraw probabilities. Use iterative
traversals and sufficiently wide sums for D. Avoid dense pair matrices,
matrix exponentials in production and allocations per event.

### 3. Prove correctness before optimising

* Test forest roots, unary paths, polytomies, internal samples, nonsorted
  node IDs, recurrent mutations, reversed encoding, a single site, all
  missing, homozygotes only, and long heterozygous runs at ranks 2 and 4.
* Include multiple breakpoints between sites, simultaneous edge changes,
  disappear/reappear, an empty interval, exact breakpoint sites, flat and
  nonlinear maps, f = 0 and 1, tiny and very large hazards. Check mass,
  nonnegativity, constant preservation on fixed trees, split-interval
  equivalence, adjoints, repeated runs and checkpoint replay.
* Extend #45's dense CUnit and Python references independently. Compare
  random small panels to double precision (initial absolute tolerance
  1e−10 for probabilities). Log worst differences and investigate any
  hard-call change away from a numerical tie. Include invalid inputs,
  error recovery and unchanged existing model outputs. Run both complete
  test suites and sanitizers before publishing performance claims.

### 4. Measure compression explicitly

Profile uncompressed code before choosing optimisations. Reuse target-independent
map increments and tree events across calls. Benchmark the historical tiled
grouping in lib/joint.cpp and scripts/joint_partition.inc. For a compressed
path retain group multiplicities, within-group residuals, their survival
through clocks and forward/backward cross-products. Compare against the
uncompressed implementation at the same rank for multiple tile sizes,
including one, before using it for production comparisons.

Track active donors, processed groups, tree events between sites, time in
transition versus observation and replay, wall and CPU time, peak RSS and
checkpoint memory. Separate index construction, panel preparation and
per-target solves. Record hardware, concurrency and compiler flags. Reducing
the donor pool changes the model. Report selected panels separately from
lossless compression. If a whole-arm run exceeds resources, give the measured
scaling curve and largest successful full-donor run.

## Evaluation sequence

### A. Reproduce the frozen simulation experiment

Read [PROTOCOL.md](results/joint/PROTOCOL.md), fit.json and beagle.json in
that directory. Adapt scripts/joint_native.py to #45's new API in a separate
driver. Use scripts/joint_eval.py for masks and scoring and joint_report.py
for inference. Reuse verified caches or regenerate from scripts/joint_run.sh
without retraining or overwriting the frozen configuration. Give the
solver only unphased typed counts, with −1 elsewhere.

For the 128-donor experiment use H(x) = (g + l) × x × 0.0004 / 128,
f = l/(g + l). These are the frozen hierarchy settings.

| Common markers | Global g | Local l | Mismatch per homolog | Rank |
|---|---:|---:|---:|---:|
| 25 | 0.5 | 0.5 | 0.0005 | 4 |
| 100 | 2 | 2 | 0.0005 | 4 |

Check a development subset first. Then run all 90 panels (IDs 70–99
in pan, split and mix), 12 diploids, both nested masks and both true
and tsinfer donor ARGs. Check identical sites, donor genotypes, allele
order and target exclusion. Compare per-target native predictions with
the research kernel before pooling. Include continuous global at matched
total hazard, #45 conserving with per-gap rho = −expm1(−ΔH), tuned
sample-only and frozen default and tuned unphased Beagle 5.5 controls.
Keep the original settings of each frozen baseline.

Report pooled hidden dosage RMSE from summed SSE and counts, typed switch
errors per informative link, link Brier score and breakdowns by design,
density and tree source. Bootstrap 10,000 paired panels stratified by
design, keeping all targets and both masks together. Reproduce the original
true-ARG criteria versus tuned Beagle by checking that the upper 95% limits fall below 1 for the
RMSE ratio and below 0.005 for excess switch probability. The historical
point estimates are .164904 and 1.568% for hierarchy versus .173736 and
2.013% for tuned Beagle. These data are a replication check.

**Isolate the value of the hierarchy.** Report paired differences and
intervals against continuous global and conserving on inferred as well
as true trees. The historical conserving RMSE was .165840. Beating Beagle
alone cannot establish that local clocks justify their cost. If settings
or model semantics change, freeze them on development data and register
new independent seeds before confirmation. Run the existing larger growth
and constant-size panels as transfer checks, including 2,048 donors and
long intervals. Keep original common-marker masks and label exploratory
contrasts separately.

### B. Separate donor selection from transition effects on rice

1. On identical short intervals compare full donors, up to 24 and up to
   96 selected leaves crossed with conserving, continuous global and
   hierarchy. Start with the pilot and distal slices in scripts/joint_rice.py,
   including targets 3 and 5. Use identical boundaries and flanks within
   each contrast. Use the same selection for every transition. Preserve
   intervening trees in the projected control or measure the additional
   effect of marker-only projection separately.
2. Use all 37,870 donors for a chromosome-arm benchmark on chr3-right-t30
   target 3. Follow the historical NAM map with H = 3 × 0.04 × 3,000,000
   × cM / 37,870, f = 0.5, mismatch 0.04 and rank 2 (historical tile size 96). Check the historical
   .15798 RMSE and 783 disagreements over 3,165 links. Compare with
   matched cached unphased Beagle (.16131 and 880). Run rank 4 separately
   to distinguish rank effects from transition effects. Verify map units,
   REF/ALT encoding, samples, positions and typed genotypes.
3. Estimate cost from the pilot. Run all four arms and 50 targets where
   feasible, preserving a complete matched comparison for any reduced
   panel used. Reuse scripts/inheritance_beagle.py and the scoring rules
   in [INHERITANCE.md](INHERITANCE.md). Report scope explicitly, including
   omitted runs and reasons. Score all hidden calls and typed heterozygote
   links against stored WGS phase. Report target 3 separately and pooled
   results with and without it. Do not tune on rice.

## Handoff back to the reviewer

Deliver linked draft PRs with a reproducible runner, exact revisions,
commands, seeds, input checks, raw per-target metrics, pooled tables,
correctness differences and resource measurements. Keep large generated
inputs local. Report what was pushed. Give separate conclusions on
whether the port reproduces the research kernel, whether local clocks
improve inferred-ARG performance enough to justify the cost, and how
much accuracy is lost by restricting donors. Keep the model opt-in
pending review. Do not merge either PR.
