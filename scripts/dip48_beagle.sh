#!/bin/bash
# Time real four-thread inference with the already prepared full reference.
set -euo pipefail
echo '7319f4af9638be05c18dcc1bfb8fb41a58a09293507ebf0d54617d0e40df5a70  work/beagle.jar' | sha256sum -c
for arm in "$@"; do
    path=../rice-data/run/dev/tuning/beagle/"$arm"
    job=work/dip48/beagle-"$arm"
    /usr/bin/time -f "%e %U %S %M" -o "$job.time" java -XX:ActiveProcessorCount=4 -Xmx10g -jar work/beagle.jar \
        ref="$path/donors.bref3" gt="$path/unphased.vcf" out="$job" seed=73 nthreads=4 \
        map="$path/nam-1.map" em=false ne=3000000 err=0.08 cluster=0.0005 >"$job.stdout"
    cmp <(gzip -dc "$job.vcf.gz" | grep -v '^##') \
        <(gzip -dc "$path/unphased-nam-1-3000000-0.08-1600-0.0005-73.vcf.gz" | grep -v '^##')
    cat "$job.time"
done
