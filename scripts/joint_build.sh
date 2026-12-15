#!/bin/bash
set -eu
mkdir -p work/joint
for rank in 2 4 8 16; do
    g++ -std=c++17 -O3 -march=native -DLANES=$((2*rank)) -shared -fPIC scripts/joint.cpp -o work/joint/tmp-$rank.so
    mv work/joint/tmp-$rank.so work/joint/r$rank.so
done
