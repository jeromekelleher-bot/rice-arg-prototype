#!/usr/bin/env bash
set -euo pipefail
dir=../rice-data/run/dev/tuning/beagle
out=work/gap
mkdir -p "$out/classes"
if command -v javac >/dev/null; then
    compiler=(javac)
else
    compiler=(java -jar "$out/ecj.jar" -17)
fi
"${compiler[@]}" -cp work/beagle.jar -d "$out/classes" scripts/ImpStates.java
trial() {
    local prefix="$out/$1" cp=work/beagle.jar
    if [[ -s "$prefix.vcf.gz" ]] && grep -q "jar finished" "$prefix.stdout" 2>/dev/null; then return; fi
    if [[ $1 != stock* ]]; then cp="$out/classes:$cp"; fi
    java -Dpanel="${1%0}" -Xmx6g -cp "$cp" main.Main ref="$dir/donors.bref3" gt="$dir/phased.vcf" \
        out="$prefix" seed=73 nthreads=1 map="$dir/nam-1.map" em=false \
        ne="$2" err="$3" cluster="$4" imp-states="$5" >"$prefix.stdout" 2>&1
    if [[ $1 != stock* ]]; then grep 'Fixed panel' "$prefix.stdout"; fi
}
trial full 3000000 0.08 0.0005 37870
trial stock0 3000000 0.08 0 1600
trial full0 3000000 0.08 0 37870
for name in stock union random nearest; do
    trial "$name" 3000000 0.08 0.0005 1600
done
