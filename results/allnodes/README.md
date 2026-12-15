# All-node ARG-LS experiments

See the [research plan](PLAN.md) for the decision rule and remaining controls.

## Calibrating upstream tsls

On the first ten accessions, the best of 12 shortlisted settings was
`conserving` with the NAM map, rate multiplier 3 and mismatch probability
0.04. It gave 0.080140 dosage RMSE versus 0.078561 for phased Beagle
(+2.01%). We froze this setting for validation on the other 40 accessions.
The [calibration table](calibration.csv) pools squared errors over 96,156
hidden pilot sites and 98,758 hidden distal sites per accession before
taking the square root. Selection used these same ten accessions.

For the first query in each interval, matching per-destination switch odds
between `tree_nodes` and `all_nodes` gave maximum absolute differences in
allele probabilities below 2e-13. The grid uses a fixed median node-count
correction for `all_nodes`, so rows with the same multiplier need not coincide.

## Numerical feasibility

The [timings](feasibility.csv) cover the first two diploids and 2,000 pilot
sites, one run each after setup. We used global redistribution at departures,
global rate 0.1, local rate 1 where applicable and mismatch probability 0.08.
These tiny runs check computational cost. They cannot establish accuracy
relative to Beagle. The solver processes every intervening marginal tree.

## Reproduce on the benchmark VM

Use the phased inputs and cached Beagle dosages from the weights and pilot
experiments. Point PYTHONPATH at a built tsls checkout of 4c3aed6 and use
the rice environment with SciPy. Run from the repository root.

```sh
mkdir -p work/allnodes
g++ -std=c++17 -march=native -O3 -shared -fPIC scripts/an_kernel.cpp -o work/allnodes/kernel.so
export PYTHONPATH=../../tskit-dev/tsls-an-base OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for script in benchmark native tune report validate; do
    uv run --no-project --python work/a2/bin/python --with scipy python scripts/an_${script}.py
done
uv run --no-project --python work/gap/sim/bin/python python scripts/an_simulate.py
```

The simulation generator produced 40 paired true and inferred reference
genealogies for each of three demographic designs. Scoring is pending.
