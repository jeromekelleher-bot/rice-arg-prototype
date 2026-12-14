#!/usr/bin/env bash
# Run from the rice checkout using the frozen tsinfer API on this VM.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
path_python() {
    uv run --no-project --python work/a2/bin/python --with scipy==1.18.1 python "$@"
}
for method in "$@"; do
    for option in '' '--mask'; do
        path_python scripts/path_match.py "$method" $option --workers "${WORKERS:-4}"
        path_python scripts/path_score.py "$method" $option
    done
done
