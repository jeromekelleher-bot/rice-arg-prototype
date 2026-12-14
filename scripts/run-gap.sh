#!/usr/bin/env bash
# Run from the repository root with the archived pilot products available.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
py=work/a2/bin/python
mkdir -p work/gap results/pilot-100k/gap
echo "7319f4af9638be05c18dcc1bfb8fb41a58a09293507ebf0d54617d0e40df5a70  work/beagle.jar" | sha256sum -c
g++ -O3 -march=native -ffast-math -shared -fPIC scripts/leaf_ls.cpp -o work/gap/leaf.so
work/gap/sim/bin/python scripts/simulate_gap.py
"$py" scripts/copying_gap.py prepare
bash scripts/gap-beagle.sh
"$py" scripts/copying_gap.py score stock full stock0 full0 random nearest union
"$py" scripts/local_panel.py
"$py" scripts/local_panel.py repeat
"$py" scripts/local_panel.py leaf
"$py" scripts/local_panel.py transfer
"$py" scripts/copying_gap.py project
"$py" scripts/copying_gap.py leaf bp,1e-5,0.001 bp,1e-5,0.08 bp,3e-5,0.001 bp,3e-5,0.08 \
    nam,1e-5,0.001 nam,1e-5,0.08 nam,1.7534549252825783e-5,0.08
"$py" scripts/copying_gap.py trees bp,3e-5,0.001 bp,1e-4,0.001 bp,1e-5,0.08 bp,3e-5,0.08 \
    nam,1e-5,0.001 nam,1e-5,0.08 nam,1.7534549252825783e-5,0.08
"$py" scripts/gap_summary.py
