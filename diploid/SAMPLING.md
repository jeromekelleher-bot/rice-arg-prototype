# How far can we sample paired paths from unphased genotypes?

For one diploid at a time, hold the donor ARG fixed. Return a posterior
over two copying paths and the phase of the observed heterozygotes.
The main deliverable is a table showing where **exact draws, weighted
draws or neither** give useful uncertainty within a compute budget.
Report the range by observed heterozygotes (H), sites, donor panel and
ARG source. Never feed sampled paths back into the reference.

The [pilot](https://github.com/jeromekelleher-bot/rice-arg-prototype/blob/3a53984/results/threading/native/README.md)
averaged 188 effective draws out of 256 for merge histories versus 107
for adjacent links at H = 12. It used synthetic runs of heterozygotes.
The open question is whether a small number of complete phases dominates
the weights on natural queries, especially when phase uncertainty is
correlated over long distances. Accurate single-site dosages alone cannot
answer this.

## 1. Make repeated draws affordable

Assume [tsls #52](https://github.com/tskit-dev/tsls/pull/52) has landed.
Rebase [#53](https://github.com/tskit-dev/tsls/pull/53) and pin both
revisions, compiler, dependencies and machine in the run manifest.

1. Keep the scalar proposal as a reference. Use LogLikelihood for exact
   enumeration. Add a reusable proposal workspace for a fixed index,
   target, rates, model, method and rank. Compute the merge history or
   link probabilities once. The current propose call repeats this work
   for every draw. Test invalidation on a changed query.
2. Draw labelled phases cheaply. Group identical phases up to global
   exchange, retaining the original labels, multiplicities and proposal
   probabilities. Cache the two likelihoods per distinct pair. Use
   PathSampler.run_many for repeated identical homolog inputs with
   independent randomness even when both homologs agree. For unique
   inputs needing paths, take the score from the same scalar draw.
   Measure the fraction of reusable inputs before counting on speedups.
3. First screen weights with scores alone. For full weighted estimates
   sample paths conditional on each proposal and stream weighted summaries.
   If only K path pairs are needed, separately test resampling K phases
   from the weighted pool then drawing fresh conditional paths. Report
   the original weight diagnostics and added resampling error. Duplicating
   a high-weight phase cannot repair missing modes.
4. Share one read-only index across workers, one workspace per worker.
   Bound caches by bytes, stream batches of eight and keep only sufficient
   statistics, a few replayable examples and seed manifests. Time index
   setup, proposal preparation, scoring, traceback and summarisation
   separately. Compare against repeated scalar calls including setup for
   1, 16 and 64 draws. Verify distributions after batching and deterministic
   replay across worker counts.

Start with conserving copying to match the [dip48 study](../results/dip48/README.md).
Check all three models on tiny cases. Hold model, site order, allele coding,
recombination, mismatch and missing emissions fixed across methods.
At hidden sites use missing calls and zero mismatch. Check that the hidden
emission is neutral in both likelihood kernels. Reconstruct hidden counts
from the two matched haplotypes. Score phase from the oriented observations,
since a copied allele can disagree with a typed call.

## 2. Establish what is correct

* Extend the #53 changing-forest tests with an independent dense pair-state
  recursion or exhaustive path enumeration on tiny trees. Check evidence,
  phase probabilities, donor occupancy, parent changes and two-site events.
  Include empty observations, H = 0, 1, repeated homozygotes, disappearing
  donors, zero recombination, impossible calls and numerical underflow.
  Validate active parents, complete segment coverage and typed counts.
* On short real and simulated queries enumerate the 2^(H−1) orientations
  up to exchange (one for H = 0). Weight each by the product of two
  haploid likelihoods, double the sum only for H > 0. Check exact run_many
  across H = 4/5 and 12/13, including rejection above 12. On small panels
  independently mix conditional haploid marginals over orientations.
  Check global label symmetry and same-phase probabilities at all lags.
* Compare merges and links at ranks 2 and 4, with 1 and 8 on a diagnostic
  subset. For every labelled phase on tiny cases evaluate the actual
  proposal probability including the uniform mixture. Check support,
  normalisation and the reported log weight log L1 + log L2 − log q.
  Compute the population ESS fraction 1 / sum(p²/q) for normalised
  labelled target p. This can reveal a missed mode even when empirical
  weights look excellent. Keep zero-weight draws in the denominator.
* Require deterministic log evidence agreement within 1e-8 on small
  finite cases and probabilities within 1e-9. For stochastic tests use
  32 independent batches of 256 on tiny cases. Compare batch errors to
  simulated exact-draw envelopes at matched budgets, including a simultaneous
  99% envelope for prespecified event frequencies. Investigate failures
  before scaling. Check the mean of unnormalised weights against evidence
  in linear space using log-sum-exp. Report finite-sample bias of normalised
  estimates separately.

## 3. Freeze two complementary workloads

### Real rice

Use [an_data.py](../scripts/an_data.py) and the [arm runner](../scripts/dip48_arm.py)
with the four chr2/chr3 left and right donor ARGs, all 37,870 reference
haplotypes and 50 held-out WGS accessions. Verify target exclusion,
positions, map and allele polarity. Mask to unphased HDRA counts. Use
the dip48 map multiplier 3 and typed mismatch 0.04. Preserve node IDs
when cropping and reset the initial recombination probability to zero.

I counted heterozygotes in the four cached work/weights arm files. For
each accession take truth[:, typed], split from the first marker into
consecutive complete 256-marker blocks and count entries equal to one.
Discard the last partial block per arm for this inventory only.

| Arm | H = 0 | 1–4 | 5–12 | 13–32 | >32 |
|---|---:|---:|---:|---:|---:|
| 2 left | 1650 | 1076 | 101 | 46 | 77 |
| 2 right | 2865 | 1754 | 159 | 66 | 156 |
| 3 left | 2487 | 1339 | 133 | 75 | 116 |
| 3 right | 2091 | 1299 | 93 | 54 | 113 |

Use chr2 for development and reserve chr3 for confirmation of the frozen
sampler settings. These arms have already been studied for smoothing.
Report two samples separately, using a fixed RNG seed 5301 and sorted IDs.

* **Representative**. Select two blocks uniformly without replacement
  per accession per arm, 400 queries in total. Keep H = 0 as a speed
  and path control and exclude undefined phase metrics from denominators.
* **Stress**. Add up to 12 queries per nonempty H bin per arm, balancing
  accessions before taking repeats. Extend one example per bin per arm
  to nested 64, 256 and 1,024 typed markers where possible. Record actual
  H, span in cM and total sites. Include target 3 explicitly and show
  pooled results with and without it. It contributed 12,736 typed
  heterozygotes across the four arms.

Use WGS genotypes for hidden-call prediction and WGS phase as a proxy.
Do not score rice against a presumed true copying parent. Compare cropped
and longer contexts on identical central sites, retaining the flanks to
measure boundary effects. Never concatenate independent windows into a
claimed whole-arm draw.

### Simulated human ARGs

Reuse [an_simulate.py](../scripts/an_simulate.py) and the
[dip48 simulation runner](../scripts/dip48_sim.py). Pair a true donor
genealogy and a tsinfer reconstruction from the same donor haplotypes.
Remove all 24 target chromosomes before inference, retain donor-segregating
sites and verify identical donor genotypes and positions. Store the full
genealogy separately for scoring only.

* Use 250 kb, 128 donor haplotypes, 12 held-out diploids, panmictic,
  split and admixed histories, and nested 25/100 common markers. Use
  hazard multipliers 1 and 4 respectively and mismatch 0.0005.
  Develop on existing panels 10–12 per design. After freezing settings,
  generate ten new panels per design using ancestry seeds 80000 + 1000d + i
  for d = 0, 1, 2 in the order above and i = 0…9. Mutations add 10000.
  Both masks, both trees and all targets give 1,440 confirmation queries.
  Extend to 30 panels per design only for unresolved confidence intervals
  and available budget, reporting the initial ten separately.
* Stress longer queries with [known.py](known.py) and the
  [growth masks](../scripts/joint_growth.py). Use 2 Mb, 128 and 2,048
  donor haplotypes, eight targets, sparse and dense masks, six fresh
  growth replicates per size (seeds 83000–83005 and 84000–84005).
  Start with one target on the true ARG per size and mask. Add inferred
  trees on the same donors after timing the first pair. Keep the two
  panel sizes as independent replicates. Include a 0.1% typed allele
  flip sensitivity on development panels, retaining clean truth.
* For a direct path calibration control, simulate two independent paths
  under the fitted copying model on small fixed ARGs, emit alleles with
  the specified errors and hide phase. Check coverage of 90% posterior
  sets for unordered parent pairs at fixed sites and intervals for
  parent-change counts, allowing for discrete overcoverage. On coalescent
  data compare inherited haplotypes with known phase and measure local
  proximity to the held-out lineages using [an_pairs.py](../scripts/an_pairs.py).
  A copying switch is not a recorded ancestral recombination. Never
  compare raw node IDs across true and inferred trees.

## 4. Measure uncertainty and cost together

Use exact sampling as a reference where affordable. Run the existing
tsls.Diploid smoother at matched rank as a deterministic marginal baseline.
Compare with cached unphased Beagle only on verified identical inputs and
context, for hard phase and dosage. Neither baseline supplies path truth.

For each query store raw counts, sums of errors and a compact diagnostic
row keyed by panel, mask, target, interval, model, method, rank, budget
and seed. Save the input hashes and a deterministic seed derived from
these keys. Use the same query subsets across methods.

| Question | Primary measurements |
|---|---|
| Did the proposal miss mass? | ESS = (sum w)² / sum w², ESS per CPU second, maximum normalised weight, zero weights, distinct phases modulo exchange, log evidence variation across seeds |
| Are whole draws useful? | Same-phase Brier score at adjacent typed heterozygotes and lags 4 and 16, probability of no phase error across a block, hidden two-site genotype probabilities at fixed distance bands, distribution of parent changes |
| Are predictions calibrated? | Three-class genotype Brier score, reliability plots with counts, dosage RMSE by donor frequency (<1%, 1–5%, ≥5%), switch errors and link Brier by H and genetic distance |
| Does it scale? | Cold and warm wall time, process CPU, peak RSS, returned bytes, effective pairs per second and cost per target relative to one smoother call |

Compute weighted event indicators within each query before scoring.
For block phase use posterior mass on the observed phase up to a global
swap and assess calibration of the most probable block against truth.
For two-site predictions sample 100 hidden pairs per query with a fixed
seed across 0–10, 10–50 and >50 kb where available, scoring the nine
ordered genotype outcomes by Brier score. Report failures and empty
bins. Compare against the product of marginal predictions to quantify
the value of retaining dependence. Report tails and worst cases alongside
medians. Keep natural and enriched workloads separate.

Use paired 95% bootstrap intervals with 2,000 resamples of accessions
across arms for rice and of genealogies within design for simulations.
Keep masks, targets, trees and method comparisons together within each
resampled unit. Recompute pooled errors from counts. Quantify Monte Carlo
variation separately across seeds. If a stratum has too few independent
units, show individual results and leave its recommendation provisional.

## 5. Bound the runs and decide where to stop

These are proposed engineering budgets and tolerances. Freeze them with
the manifest before confirmation. Use four CPUs, one BLAS thread, a
12 GiB process limit and at most 5 GiB of new retained benchmark outputs.
Run one arm at a time. Start with one worker and increase only after
measuring the shared index and incremental workspace. The earlier
[four-arm smoother](../results/dip48/README.md) already used 18.78 CPU
hours and peaked at 11.43 GiB. Sampling every arm 256 times is outside
this initial study.

| Stage | CPU cap | Work and exit condition |
|---|---:|---|
| Correctness | 2 h | Tiny tests, then short natural H bins. Limit enumeration to H ≤ 8 by default and one H = 9–12 example per species on small panels. Stop on a failed invariant. |
| Development | 6 h | Time 16 queries per species spanning H, both proposals and ranks 2/4. Use nested 16/64/256 prefixes and four seeds on a diagnostic subset. Select the cheapest passing setting per H bin, then freeze it. |
| Confirmation | 24 h | One fixed 64-proposal batch per query for the selected method, matched smoother, both proposals and four seeds on a prespecified 10% audit subset. Use direct exact draws for cheap low-H bins. |
| Scale | 16 h | Growth panels and progressively longer full-reference rice queries. Try one median-H accession and target 3 on one continuous arm only if projected to fit. |

Time a pilot per workload, including extraction and output. Forecast
remaining CPU using the 90th percentile per stratum times pending counts.
If over budget, first drop optional diagnostic ranks, then
reduce balanced whole panels or windows using a seeded priority order
before looking at scores. Preserve all paired comparisons. Stop a job
at the remaining stage budget or RSS limit. Log censored jobs, completed
denominators and reasons. Resume from atomic per-query shards. Never
treat a timeout or an all-zero batch as a successful sample.

Propose weighted sampling for a given regime only if all of these hold.

1. At least 90% of queries at 64 proposals have ESS ≥ 16 and maximum
   normalised weight ≤ 0.25. Count failed batches against this threshold.
2. On the repeated audit, the 90th percentile across queries of the
   across-seed RMS deviation from the seed mean for same-phase probabilities
   is ≤ 0.05. Check hidden pair probabilities similarly. For tractable
   cases require mean absolute event error ≤ 0.05 against exact probabilities.
   Agreement across seeds alone cannot establish correctness on long queries.
3. For confirmation, the paired upper 95% limits for excess genotype
   and adjacent-link Brier scores versus the matched smoother are each
   ≤ 0.005 where defined. Report path calibration and long-lag results
   separately. Require a measured cost for 16 effective pairs within
   ten times one smoother call and the memory limit.

If 64 fails, use the preplanned 256-draw diagnostic to distinguish Monte
Carlo noise from persistent collapse. Quote its full cost. Keep exact
sampling where it passes the resource check. If whole queries fail,
report the longest supported local context and test overlapping windows
with central scoring only. A future conditional block sampler would need
its own validation of boundary states and long-range dependence.

Publish the frozen manifest, runner and tests, compact per-query results,
accuracy versus CPU curves, ESS tails by H and a decision table for
each workload. State explicitly which regimes remain untested. Keep the
raw ARGs, genotypes and per-draw paths out of git.
