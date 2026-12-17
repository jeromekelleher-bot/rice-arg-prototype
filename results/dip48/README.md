# Joint imputation on full donor trees

This study accompanies [tsls #48](https://github.com/tskit-dev/tsls/pull/48).
The starting points are tsls 78b95a0 and rice 2e63213, the same as the
plan. All timings below are measurements on four logical AMD EPYC 9R14
CPUs with 15.25 GiB RAM and no swap. BLAS uses one thread. Costs from
other machines in the earlier reports do not enter these comparisons.

## Final validation

**The full-reference conserving solver at rank two made 407 fewer
switch errors than Beagle 5.5 and had 0.00182 higher dosage RMSE.**
The direction of each difference was the same on all four arms.
All 200 target-arm solves finished on the four-CPU VM. The two
methods used the same masked individuals and unphased HDRA counts.
The phase comparison uses WGS as a proxy for truth. The simulation
result below, where phase is known, uses a different rank and setting.

| Arm | Hidden calls | Links | RMSE tsls / Beagle | Switches tsls / Beagle |
|---|---:|---:|---:|---:|
| 2 left | 47,452,050 | 7,238 | 0.09020 / 0.08848 | 1,765 / 1,804 |
| 2 right | 80,769,700 | 13,759 | 0.08542 / 0.08366 | 2,828 / 2,955 |
| 3 left | 64,475,700 | 10,391 | 0.08365 / 0.08239 | 2,247 / 2,373 |
| 3 right | 60,158,350 | 9,460 | 0.08192 / 0.07933 | 2,158 / 2,273 |
| **Pooled** | **252,855,800** | **40,848** | **0.08508 / 0.08326** | **8,998 / 9,405** |

[Paired bootstrap intervals](accessions.csv) use 10,000 resamples of
the 50 accessions with replacement. Each draw keeps all four arms and
both methods together. Pooled RMSE is the square root of total squared
error divided by hidden calls. The tsls minus Beagle RMSE difference
had a 95% interval of +0.00105 to +0.00257. The switch-rate difference
was −1.00 percentage point (95% interval −1.84 to −0.11). Removing
target 3 leaves 5,872 versus 6,022 errors over 28,116 links. The
interval then includes zero (−1.63 to +0.009 percentage points).
The dosage difference persists (+0.00142 to +0.00269).

In the [stratified results](cohort.csv), target-arm pairs with at least
100 observed heterozygotes account for 403 of the 407 fewer switches.
Only four separate the methods on the remaining 6,609 links. Excluding
the 337 links within 1e-10 of a tsls phase tie leaves 8,829 versus
9,236 errors. The tsls link Brier score was 0.14219. Beagle reported
hard phase only. Beagle had lower pooled dosage RMSE in each of the
three frequency bands.

### Resources on this VM

All four batches passed the [pre-launch forecast](forecast.json).
The [recorded times](timings.json) sum to **4.86 hours elapsed and
18.78 CPU hours**, versus 5.12 and 19.06 expected. Peak process RSS
was 11.43 GiB with four workers sharing one index. Each arm ran in
a separate process. The table includes input verification, index
construction, inference, scoring and compact output. First result is
time since the process started its measurements. The first-batch
columns exclude setup. All 16 repeated trial scores matched exactly.

| Arm | Setup s | First result s | First four s (forecast) | Total s | Peak GiB |
|---|---:|---:|---:|---:|---:|
| 2 left | 21.3 | 257.9 | 262.7 (274.5) | 3,291 | 7.28 |
| 2 right | 31.3 | 472.7 | 462.9 (463.7) | 5,646 | 11.43 |
| 3 left | 29.2 | 365.5 | 362.7 (375.2) | 4,446 | 9.18 |
| 3 right | 26.0 | 337.0 | 331.3 (342.2) | 4,117 | 8.41 |

Beagle completed all four 50-target jobs in 411 seconds with prepared
references. It remains much faster for cohort inference. The time
comparison includes different output formats and the tsls scoring pass.
Dense work at observed markers and donor visits in large mutation
subtrees remain the main costs. The number of active rows and their
memory locality matter even when the allele split can be computed
without visiting every donor.

## Choice before cohort validation

Use **conserving, rank two**. Every arm keeps all 37,870 reference
haplotypes and every eligible internal donor. Each target is independent
and each arm is continuous. Both chromosome 2 windows use the complete
original node ID space and marker grid. The pilot has 97,959 sites.
The distal interval uses the last 100,000 sites of chromosome 2 left.
Cropped windows are for comparing tsls settings only. WGS phase is a proxy.

| Window | Targets | Rank two RMSE | Rank four RMSE | Switches (two / four) | Links |
|---|---|---:|---:|---:|---:|
| Pilot 10k | 0–7 | 0.06465 | 0.06473 | 13 / 13 | 38 |
| Distal 10k | 0–7 | 0.09503 | 0.09472 | 8 / 6 | 29 |
| Pilot 97,959 | 3, 5 | 0.10294 | 0.10285 | 80 / 80 | 332 |
| Distal 100k | 3, 5 | 0.12092 | 0.12058 | 52 / 52 | 168 |

Rank four has a small advantage on the larger windows. On target 3 it
cost 36.51 versus 19.09 seconds in the pilot and 54.55 versus 25.22 in
the distal interval on c1f87e2. Rank two halves full-width row storage.
When few heterozygotes are present the reachable ranks can be identical.
In the [three development panels](dev.csv), conserving rank two on true
trees had RMSE 0.14676 and 16 switches versus 0.14643 and 15 at rank
four. Tree nodes did best on inferred trees for RMSE (0.14840 at rank
four). Conserving was competitive across these criteria and the only
model with compressed missing stretches. Dropping departure mass changes
both forward normalisation and the backward mixture, so treating the
other two as conserving would change their posteriors.

## Experiments

Single-target pilot, 2,000 sites, target 3, conserving rank four.
Peak RSS includes the process, input, index and results. These are
exploratory observations. See [measurements](windows.csv) for individual
runs, ranks, repeated calls, models and intervals. A blank difference
means that no baseline arrays were compared for that row.

| Revision | Change tested | Wall s | Peak MiB | Max genotype change | Decision |
|---|---|---:|---:|---:|---|
| 78b95a0 | Original | 7.770 | 350 | reference | Profile dense contractions |
| 770d5d6 | Recycle later checkpoint slots | 7.959 | 276 | 0 | Keep for memory only |
| 528172e | Reuse dot products, visit derived subtrees | 3.838 | 277 | 1.23e-12 | Remove dense missing steps next |
| c1f87e2 | Bound affine stretches, record entry exceptions | 0.733 | 118 | 1.22e-12 | Tune contractions and emissions |
| eea6137 | Donor-major short products and unbranched scaling | 0.452 | 118 | <2e-12 | Median of three, range 0.444–0.476 |

In a separate instrumented process the original used 90 slots at 46,409
maximum active donors. Posterior contraction took 4.55 CPU seconds,
transitions 2.15, snapshots 1.19 and decoding 0.70. Movement through
trees took 0.021 seconds including moves nested inside transitions.
The gap build used ten slots. Posterior work fell to 0.327 seconds,
observations to 0.125 and movement was 0.024. See the [timer script](../../scripts/dip48_profile.sh).
Timing a nested move and its caller does not make them additive.
The dense path still scans live donors at observations and frame
boundaries. Mutation-rich or high-frequency subtrees can be expensive.
There is no donor projection or change to the phase history merge.

The driver checks arrays at absolute and relative tolerances of 1e-10
in double precision. One binary64 rounding unit times 46,409 donors
is about 5e-12. Over the compared rows the maximum absolute differences
were 1.95e-12 for genotype probabilities, 1.97e-12 for dosage, 2.55e-13
for links, 2.43e-12 for normalisation and 6.83e-13 for log likelihood.
No links flipped and no phased calls changed. These are empirical bounds,
not guarantees. The private logs record the 99th percentile and worst
flat index for each array. After testing extremely small entry masses,
93b4d4d added a direct fallback for nearly deterministic observations.
Rice and the simulation rates are outside that fallback.

## Simulation controls

The [90 frozen panels](frozen.csv) contain 2,854,440 hidden calls and
42,919 links per method. The matched unphased Beagle 5.5 control gave
0.173736 RMSE and 864 switches. Conserving rank four gave 0.165840 and
680 on true trees, 0.167217 and 693 on directly inferred trees.
Brier scores were 0.01170 and 0.01193 respectively. Beagle provided
hard phase only. The [paired intervals](paired.csv) resample 30 panels
within each design 10,000 times, preserving both masks and all targets.
The inferred-tree RMSE difference from Beagle was −0.00652 (95%
interval −0.00784 to −0.00523). The seeds were previously evaluated.
[Two-megabase transfer](transfer.csv) separates seed 201 from additional
growth and constant-size controls 7801 and 7802. The tree column hashes
node times, edges, site positions and mutation locations. It distinguishes
trees that imply identical sample genotypes.

## Reproduction

Use separate tsls worktrees with the same tskit submodule 143cd784,
GCC, setuptools and NumPy. In each, build with
`uv run --no-project "$TSLS/.venv/bin/python" setup.py build_ext -if`
using the same test environment. The compiler used -O2 -g -UNDEBUG
-std=c11 and no fast math. The source checkout needs its generated
tsls/_version.py. The measurements use the existing private rice
work directory, prepared references, map files and caches.

```bash
export OPENBLAS_NUM_THREADS=1
export TSLS="$PWD/../../tskit-dev/tsls"
export PYTHONPATH="$TSLS:$PWD/scripts:$PWD/diploid"
mkdir -p work/dip48
(cd ../rice-data/run/dev && head -4 ../../../rice-arg-prototype/results/rice-arms/trees.sha256 | sha256sum -c -)
uv run --python work/a2/bin/python --with kastore python scripts/hierarchy_inputs.py
REV=78b95a0 bash scripts/dip48_profile.sh
REV=c1f87e2 bash scripts/dip48_profile.sh
uv run --python work/a2/bin/python --with scipy python scripts/dip48_sim.py --dev >work/dip48/dev.csv
uv run --python work/a2/bin/python --with scipy python scripts/dip48_sim.py >work/dip48/frozen.csv
uv run --python work/gap/sim/bin/python --with scipy python scripts/hierarchy_infer.py work/dip48 128
uv run --python work/a2/bin/python --with scipy python scripts/dip48_transfer.py >work/dip48/transfer.csv
uv run --no-project work/a2/bin/python scripts/dip48.py pilot 2000 --models conserving --repeat 3
uv run --no-project work/a2/bin/python scripts/dip48_arm.py chr3-right-t30 --rank 2 --workers 2
uv run --no-project work/a2/bin/python scripts/dip48_arm.py chr2-right-t40 --rank 2 --workers 4 --targets 3 5 0 2
```

Set the first entry of PYTHONPATH to the baseline before running the
development control (dev-base.csv) and baseline windows. Repeat in a
fresh process for each candidate. Append the JSON lines from dip48.py
to work/dip48/RUN.log for the corresponding run and revision in
windows.csv. Run dip48_report.py on the resulting logs. The full-arm
script saves only scores under a key including the original tree, typed
mask, allele encoding, calls, rates, rank and binary. Use --resume
to reuse complete scores with a matching key. No individual genotypes
or trees are stored in this repository.

## Locality and snapshot experiments

The [instrumented counts](counters.txt) on the pilot at e0e8f8e's
predecessor c48e6b3 include 486,565 edge visits across all passes,
2,085,386 derived donors visited at 1,904 sparse sites, 287,214,052
bytes of row and ID copies and 2,003,798 of 2,215,274 saved rows
identical to a parent. Rows after the header are stage, operation, CPU
seconds and cumulative active population at function exits. Stages are
forward, replay and reverse, numbered from zero. Operation numbers
follow dip48_profile.sh. Use the clean builds for elapsed time.

* **Initial row order.** The active list begins in node order, so
  persistent sample rows remain adjacent after swaps involving other
  donors. This costs a single scan of node IDs per query. In six calls
  per variant on the 2,000-site pilot the median process CPU seconds
  dropped from 0.562 to 0.401 at rank two and 1.155 to 0.697 at rank
  four. The distal medians fell from 0.474 to 0.378 and 0.801 to 0.549.
  Retained in e0e8f8e. Compare ce8bac0 with e0e8f8e to reproduce.
* **Parent deviations.** Apply scripts/dip48_parent.patch to e0e8f8e in
  a disposable worktree. The prototype copies only differing values into
  each slot and flags inherited node IDs. Restore explicit rows first,
  then follow parents to a materialised row. The slots keep their virtual
  capacity. On the 10k pilot target 3 rank two, median peak RSS fell
  from 139 to 121 MiB. Median CPU rose from 1.048 to 1.280 seconds.
  Both gave a maximum genotype difference of 5.65e-13 or less from
  upstream. The active-row implementation fits the VM and is faster.

The [individual trials](experiments.csv) are low-priority processes
during concurrent arm work, with noisy CPU and cache availability.
They use alternating order (AB, BA, AB). They are separate from clean
paired runs. The [first chromosome 3 right trial](early3r.jsonl) used
two workers and [chromosome 2 right](early2r.jsonl) used four. Both
preceded the row-order change. peak_kib and rss are process high-water
marks in KiB including all resident workers.

Both direct inferred transfer inputs report tsinfer 0.5.0 with
from-tree-sequence followed by infer in provenance. The 128-donor
input was rebuilt with hierarchy_infer.py. The 2,048-donor file was
the original 2048-201.trees. The full index and independent solver
workspaces share no mutable per-query frames. A worker's computed
values and pair products depend on its own observed counts, rates
and rank. Retaining a dense product matrix per node would require
64 doubles per node at rank four (about 808 MiB for chromosome 2
right per worker), before storing factors or checkpoints. The bounded
approach keeps one pair cache per worker.

## Matched Beagle timing

We ran `bash scripts/dip48_beagle.sh chr3-right-t30 chr2-right-t40 chr2-left-t24 chr3-left-t34`
serially with the 27Feb25.75f build of Beagle 5.5, four threads and
a 10 GiB heap. The [measured Java runs](beagle.csv) used the prebuilt
donors.bref3 files, unphased queries, NAM map, fixed effective size
3,000,000, error 0.08, cluster 0.0005 and seed 73. On each arm all 50
individuals were in a single job. We compared the decompressed VCF
header and every data row against the verified predictions, ignoring
the metadata lines with the job path and date. All four matched exactly.
The combined inference cost including VCF output was 411.34 seconds
wall and 1,440.96 seconds CPU. Reference conversion, scoring and the
verification pass are outside these times. Similarly the tsls jobs
start with the already built [original ARGs](../rice-arms/README.md).

## Paired release measurements

Run `bash scripts/dip48_pair.sh >work/dip48/paired.log` for the
paired rows of [windows.csv](windows.csv). Each process measured
the first call and a second call on the same workspace. Each order
was AB, BA, AB, where A is 78b95a0 and B is e0e8f8e. These are isolated
one-worker wall seconds for target 3, 2,000 sites and rank four.
Index construction and scoring are outside the timed call. RSS includes
input and index. These speedups apply only to these windows.

| Region | Build | Median first | Median reused (range) | Median peak MiB |
|---|---|---:|---:|---:|
| Pilot | A | 7.943 | 7.796 (7.739–7.900) | 351 |
| Pilot | B | 0.353 | 0.329 (0.327–0.333) | 118 |
| Distal | A | 7.963 | 7.750 (7.703–7.829) | 519 |
| Distal | B | 0.461 | 0.401 (0.400–0.405) | 408 |

The [array comparisons](differences.csv) retain maxima, 99th percentiles
and worst site or link index. The log likelihood is scalar. The updated
build passed the development simulation checks on all 864 paired rows
and reproduced the frozen controls.

As a haploid regression check, `bash scripts/dip48_haploid.sh` used
the 10,000-site pilot with one warm-up and ten calls per process.
Median CPU seconds per call over three processes were 0.29936
(0.29929–0.30007) for A and 0.29845 (0.29782–0.29878) for B.
Probabilities and normalisation factors hashed identically across
all six processes.

## Whole-arm feasibility decision before launch

**Proceed with four workers, one index at a time, conserving rank two.**
Use the uninstrumented e0e8f8e build for all arms. The measured trials
include target 3 (2,380–4,017 typed heterozygotes), target 5 (2–12),
and targets 0 and 2. All four workers were resident simultaneously.
The following times include scoring and writing compact JSON output.
Setup includes SHA-256 verification, input reads and index construction.
Raw trial headers include the actual typed heterozygote counts of all
50 accessions and peak active donor counts.

| Arm | Setup s | Four solves s | Process peak GiB | Forecast s | Conservative s |
|---|---:|---:|---:|---:|---:|
| [2 left](chr2-left-t24-trial.json) | 20.7 | 274.5 | 7.07 | 3,359 | 4,666 |
| [2 right](chr2-right-t40-trial.json) | 39.7 | 463.7 | 11.11 | 5,931 | 7,888 |
| [3 left](chr3-left-t34-trial.json) | 28.7 | 375.2 | 8.90 | 4,806 | 6,379 |
| [3 right](chr3-right-t30-trial.json) | 27.4 | 342.2 | 8.20 | 4,345 | 5,819 |

The [forecast](forecast.json) is **5.12 hours elapsed and 19.06 CPU
hours**, with a conservative case of 6.88 elapsed and 25.64 CPU hours.
For each arm we charge setup once, then the actual concurrent batch.
For subsequent targets interpolate between the mean ordinary target
and the stress target by heterozygote count, clipping at both ends.
Dispatch each to the earliest available of four workers, retaining the
measured overhead. This uses concurrent task times. The conservative
case rounds up to 13 complete batches with 30% added to setup and
the slowest batch time. This allowance is a sensitivity scenario.
Other jobs during the trials could increase the measured times.

The largest peak leaves 4.14 GiB of physical RAM for the OS and other
processes. Limit the first batch to the smaller of 120% of measured
memory and 13 GiB, and pause if the first batch exceeds the conservative
time. This is feasible within one day on this VM, including the margin.
No other large jobs should run alongside validation.

Generate the forecast with `scripts/dip48_cohort.py forecast` after
saving the four trial logs under work/dip48 (trial2r.log, trial3r.log,
trialchr2-left-t24.log and trialchr3-left-t34.log). The trial commands
use `--rank 2 --workers 4 --targets 3 5 0 2` on each original arm.
Run `bash scripts/dip48_validate.sh` for fresh validation. Add --resume
only after interruption. The report checks all 200 target-arm identities,
the totals of hidden calls and links and the frequency-bin sums.

## Whole-arm tie audit

Target 5 on chromosome 3 right went from two to three switch errors
on four links when we changed the initial row order. We reran that arm
in isolation with one worker using dip48_ties.py, first with --save on
ce8bac0 and then on e0e8f8e. Inference took 252 and 199 seconds
respectively. The [array audit](ties.txt) reports the maximum absolute
difference, 99th percentile and zero-based flat index of the maximum.
Of two links within 1e-10 of one half, one changed side. Neither of
the remaining links changed decision. The largest link probability
difference was 1.74e-14 or less. That single flip changed six phased
entries. Log likelihood was identical and the largest dosage difference
was below 1.08e-12. For this reason the cohort tables also count errors
on links outside the tsls tie band for both methods.

## Cohort measurement files

The cohort JSONL files contain one index/setup record, anonymous
target-level error sums, counts and timings, a first-batch check and
a process total. The three minor allele frequency bins are below 1%,
1% to below 5%, and at least 5%, from sample carriers in weights_carriers.py.
The rows contain no site-level predictions or genotypes. To reproduce
the final tables without the private inputs, copy the four cohort
files to work/dip48 using the same names with .log in place of .jsonl
and run `uv run --no-project work/a2/bin/python scripts/dip48_cohort.py validate`.

## All models on the chromosome 2 windows

The [complete sweep](sweep.csv) extends the development measurements
after cohort validation. The cohort choice was fixed before these runs.
Each of 288 calls used the release build e0e8f8e on one of targets 0–7.
Each region used the same crop for every setting, without additional
flanks. The pilot has only 97,959 sites. The table shows the largest
crop in each region. CPU seconds sum inference across all eight targets.
The CSV also gives target 3 separately, the median CPU time among the
other seven, and pooled link Brier scores.

| Model | Rank | Pilot CPU s | RMSE | Switches / 344 | Distal CPU s | RMSE | Switches / 201 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Conserving | 2 | 96 | 0.08082 | 86 | 167 | 0.08836 | 67 |
| Conserving | 4 | 138 | 0.08079 | 86 | 287 | 0.08799 | 67 |
| Tree nodes | 2 | 2,949 | 0.08100 | 86 | 5,557 | 0.08840 | 66 |
| Tree nodes | 4 | 4,642 | 0.08097 | 86 | 13,147 | 0.08804 | 66 |
| All nodes | 2 | 2,887 | 0.08286 | 89 | 5,185 | 0.09035 | 61 |
| All nodes | 4 | 4,018 | 0.08284 | 89 | 9,831 | 0.08962 | 62 |

Conserving rank two used about 3% of the CPU time of the other rank-two
models here. Rank four improved conserving dosage RMSE slightly in both
regions with unchanged switch counts. For target 3 alone, moving from
rank two to four more than doubled conserving CPU time in both regions.
All nodes at rank two made six fewer distal switches than conserving,
but three more in the pilot and had higher dosage RMSE in both regions.

Run these commands from the rice repository with a fresh
`work/dip48/sweep` directory for each build. The shell script resumes
completed targets. Four independent processes share the CPUs, each
with its own index, running rank four before rank two for each model.
Use the isolated paired runs above for speedups between builds.

```sh
bash scripts/dip48_sweep.sh
uv run --no-project work/a2/bin/python scripts/dip48_sweep.py
```
