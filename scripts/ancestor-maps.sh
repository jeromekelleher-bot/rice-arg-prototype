#!/usr/bin/env bash
# One matched ancestor panel per map, shared by two sample treatments.
set -euo pipefail
cd "$(dirname "$0")/.."
tune=$(realpath ../rice-data/run/dev/tuning)
root="$tune/a2"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
runner=(uv run --no-project --python work/a2/bin/python)
mkdir -p "$root/stages"
exec 9>"$root/stages/lock"
flock -n 9 || exit 0
"${runner[@]}" python -c 'import tsls; assert tsls.__version__ == "0.1.0a2"'

panel() (
    label=$1 job="$root/stages/$1/panel"
    "${runner[@]}" python scripts/ancestor_maps.py "$root" "$label"
    if [[ ! -s $job/checkpoints/group_4182.trees || ! -s $job/matched.trees ]]; then
        trap 'echo "$(date -u -Is) panel exit=$?" >"$job/status"' EXIT
        echo "$(date -u -Is) match" >"$job/status"
        bash scripts/profile-arms.sh "$job" &
        /usr/bin/time -v -o "$job/match.time" "${runner[@]}" tsinfer match \
            "$job/run.toml" -v -t 8 --cache-size 4096 --group-stop 4183 >>"$job/run.log" 2>&1
    fi
    test -s "$job/checkpoints/group_4182.trees"
    grep -q 'Stopping at group 4183' "$job/run.log"
)

branch() {
    local job="$root/stages/$1/panel" out="$root/stages/$1/$2" sample_map=$3
    if [[ ! -s $out/validation.json ]]; then
        bash scripts/rematch.sh "$job" "$job/checkpoints" 4182 "$out" "$sample_map" 8 4096
    fi
    "${runner[@]}" python scripts/panel_trials.py "$out" "$tune/queries.npz" "$out/scores" --fixed >"$out/score.log" 2>&1
}

run_pair() {
    local label=$1
    panel "$label"
    branch "$label" ancestors default
    branch "$label" both "$label"
    "${runner[@]}" python scripts/stage_scores.py "$root" "$label"
}

pids=()
for label in uniform nam-1 nam-0.1 nam-10; do
    run_pair "$label" &
    pids+=("$!")
done
failed=0
for pid in "${pids[@]}"; do wait "$pid" || failed=1; done
exit "$failed"
