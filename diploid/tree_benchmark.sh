#!/usr/bin/env bash
# Run in diploid/ with a fresh scratch directory or after benchmark.sh.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
folder=$(realpath "$1")
mkdir -p "$folder/log"
make test
if [[ ! -e "$folder/rice.npz" ]]; then
    uv run python prepare.py "$folder" --rice ../..
fi
reference() {
    local i=$1
    local k=$2
    local label="rice-$i-37870-$k-merge"
    if [[ ! -s "$folder/log/$label" || ! -s "$folder/$label.npz" ]]; then
        uv run python run.py "$folder" rice "$i" 37870 "$k" --merge --rice ../.. > "$folder/log/$label"
    fi
}
for i in {0..7}; do reference "$i" 2; done
reference 5 16
for name in tree-32-0 plain-32-0 tree-32-32 tree-128-0 plain-32-48; do
    IFS=- read -r mode width flank <<< "$name"
    args=()
    if [[ $mode == plain ]]; then args+=(--plain); fi
    uv run python tree_panel.py "$folder" "$width" "$flank" "${args[@]}"
    uv run python tree_smooth.py "$folder" "$name" 0 3 1 2 4 5 6 7 > "$folder/$name/run.jsonl"
    if [[ $width == 32 && $flank == 0 ]]; then
        uv run python tree_smooth.py "$folder" "$name" 1 2 4 6 7 --affine > "$folder/$name/other.jsonl"
        uv run python tree_smooth.py "$folder" "$name" 0 3 5 --affine > "$folder/$name/affine.jsonl"
    fi
done
uv run python tree_smooth.py "$folder" tree-32-0 5 --cap 16 --affine > "$folder/tree-32-0/exact.jsonl"
uv run python tree_results.py "$folder"
