#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
make all
echo '7319f4af9638be05c18dcc1bfb8fb41a58a09293507ebf0d54617d0e40df5a70  ../work/beagle.jar' | sha256sum -c
for seed in {101..106}; do
    uv run python known.py "$1" constant 2048 "$seed"
    uv run python known.py "$1" constant-sparse 2048 "$seed"
    uv run python known.py "$1" growth-dense 2048 "$seed"
    uv run python known.py "$1" growth 2048 "$seed"
    uv run python known.py "$1" growth 128 "$seed"
done
uv run python known_summary.py "$1"
