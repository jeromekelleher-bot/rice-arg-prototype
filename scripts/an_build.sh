#!/bin/sh
# Build in a private directory so running workers keep their mapped binaries.
set -eu
dest=work/allnodes
mkdir -p "$dest"
temp=$(mktemp -d "$dest/build.XXXXXX")
trap 'rm -rf "$temp"' EXIT
build() {
    "${CXX:-g++}" -std=c++17 -march=native -O3 -Wall -shared -fPIC \
        -DLANES="$3" "scripts/an_$1.cpp" -o "$temp/$2.so"
    mv "$temp/$2.so" "$dest/$2.so"
}
build kernel kernel 4
build flow flow 4
build tiles tiles 4
build tiles tiles8 8
cp "$dest/tiles8.so" "$temp/transfer.so"
mv "$temp/transfer.so" "$dest/transfer.so"
