#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
folder=$(realpath "$1")
make all
if [[ ! -e "$folder/rice.npz" ]]; then
    mkdir -p "$folder"
    uv run python prepare.py "$folder" --rice ../..
fi
if [[ ! -e "$folder/forest--1.csv" ]]; then
    uv run python forest_bench.py "$folder" -1
fi
cp "$folder/forest--1.csv" results/forest-arm.csv
for pair in "0 3" "305000 32" "610000 3" "915000 32" "1220000 14"; do
    read -r start target <<< "$pair"
    uv run python forest_bench.py "$folder" "$start" "$target"
done
awk 'FNR>1 || NR==1' "$folder"/forest-{0,305000,610000,915000,1220000}.csv > results/forest-windows.csv
