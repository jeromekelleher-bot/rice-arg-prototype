#!/usr/bin/env bash
# Transfer the pilot settings without tuning on the arm-level outcomes.
set -euo pipefail
cd "$(dirname "$0")/.."
base=$(realpath ../rice-data/run/dev)
root=$base/tuning/beagle
test -s "$root/summary.json"
exec 9>"$root/arms.lock"
flock -n 9 || exit 0
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
arm() {
    local job="$base/$1" cpus=$2 out="$root/$1"
    while ! grep -q 'exit=' "$job/status"; do sleep 60; done
    grep -q 'complete exit=0' "$job/status"
    test -s "$job/validation.json"
    mkdir -p "$out"
    systemd-run --user --scope --quiet -p MemoryMax=48G taskset -c "$cpus" \
        nice -n 15 uv run --no-project --python work/a2/bin/python python \
        scripts/arm_beagle.py "$base" "$job" >"$out/run.log" 2>&1
}
arm chr2-left-t24 0-23 &
pids=("$!")
arm chr2-right-t40 24-63 &
pids+=("$!")
arm chr3-left-t34 64-97 &
pids+=("$!")
arm chr3-right-t30 98-127 &
pids+=("$!")
failed=0
for pid in "${pids[@]}"; do wait "$pid" || failed=1; done
exit "$failed"
