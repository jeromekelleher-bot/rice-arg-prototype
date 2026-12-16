#!/bin/bash
# Replay from the verified frozen caches. Run from the repository root.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
export UV_PYTHON=${UV_PYTHON:-$PWD/work/a2/bin/python}
export TSLS=${TSLS:-$PWD/../../tskit-dev/tsls-hier}
old=${HISTORICAL:-$PWD/../../tskit-dev/tsls-oldhier}
revision=$(git -C "$TSLS" rev-parse --short HEAD)
test "$(git -C "$old" rev-parse HEAD)" = 7ce0fff931bbd5ebd7d9238d5d71121bbf3c456a
dir=${OUTPUT:-work/hierarchy-$revision-frozen}
mkdir "$dir"
cache="$dir/cache"
mkdir "$cache"
export PYTHONPATH="$TSLS:$PWD/scripts:$PWD/diploid"
native() {
    uv run --with scipy python "scripts/hierarchy_$1.py" "${@:2}"
}
historical() {
    PYTHONPATH="$old:$PWD/scripts:$PWD/diploid" native "$@"
}
echo '7319f4af9638be05c18dcc1bfb8fb41a58a09293507ebf0d54617d0e40df5a70  work/beagle.jar' | sha256sum -c
native sim "$dir/dev.csv" --dev
native sim "$dir/confirm.csv"
native report "$dir" confirm
native tiles "$cache"
historical tiles "$cache" "$dir/tile-check.csv"
export TRANSFER_CACHE="$cache"
uv run --python "${SIM_PYTHON:-$PWD/work/gap/sim/bin/python}" --with scipy python scripts/hierarchy_infer.py "$cache" 128
native transfer "$dir/small.csv" 2 --small
native transfer "$dir/audit.csv" 2 --audit
historical transfer "$dir/large.csv" 2 --tiles
native verify "$dir"
native report "$dir" transfer
if [[ ${1:-} == --rice ]]; then
    uv run --with kastore python scripts/hierarchy_inputs.py > "$dir/check.log"
    (echo 'arm,donors,targets,sites,internal_breakpoints,offsite,span_cm'
     awk 'NF==7' "$dir/check.log" | tr ' ' ,) > "$dir/inputs.csv"
    for width in 24 96; do
        g++ -O3 -shared -fPIC -DDONORS_PER_WINDOW=$((width/2)) scripts/inheritance_panel.cpp -o "$cache/select$width.so"
    done
    g++ -O3 -shared -fPIC -DDONORS_PER_WINDOW=96 scripts/inheritance_panel.cpp -o "$cache/choose.so"
    native slices "$cache" native "$dir/slices.csv"
    historical slices "$cache" tiles "$dir/tiles.csv"
    historical windows "$cache" "$dir/windows.csv"
    native projected "$dir/arms.csv" 2
    native projected "$dir/tie-audit.csv" 2 --ties
    native verify "$dir" --arms
    native report "$dir" slices windows arms
    bash scripts/hierarchy_profile.sh 2>"$dir/times.log"
    (echo 'rank,f,max_active,width,snapshot_bytes,transport_cpu,observation_cpu,replay_cpu'
     paste -d, <(printf '2,0\n2,0.5\n4,0\n4,0.5\n') <(grep '^[0-9]*,' "$dir/times.log")) >"$dir/profile.csv"
    for rank in 2 4; do
        historical arm "$rank" "$dir/arm-rank$rank.csv"
    done
fi
