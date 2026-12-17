#!/bin/bash
# Keep each target in one process with its own solver, four processes per wave.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
export PYTHONPATH="${TSLS:-$PWD/../../tskit-dev/tsls}:$PWD/scripts:$PWD/diploid"
mkdir -p work/dip48/sweep
for sites in 2000 10000 100000; do
    for panel in pilot distal; do
        for start in 0 4; do
            pids=()
            for ((target=start; target<start+4; target++)); do
                log="work/dip48/sweep/$panel-$sites-$target.log"
                if [[ -s "$log" ]] && [[ $(wc -l <"$log") == 7 ]]; then continue; fi
                uv run --no-project work/a2/bin/python scripts/dip48.py "$panel" "$sites" --targets "$target" >"$log" &
                pids+=("$!")
            done
            for pid in "${pids[@]}"; do wait "$pid"; done
        done
        echo "Finished $panel $sites"
    done
done
