#!/usr/bin/env bash
# Draw a Bernoulli sample of a read pool for the depth estimate: one
# Park-Miller LCG stream over the concatenated run files, in the given order.
#   OUT_FQ        sampled reads (uncompressed FASTQ)
#   OUT_TSV       pool_reads / sample_reads counts
#
# Usage: pool_sample.sh FRACTION SEED OUT_FQ OUT_TSV RUN.fastq.gz...
set -euo pipefail
frac=$1 seed=$2 out=$3 tsv=$4; shift 4
for f in "$@"; do pigz -dc "$f"; done \
    | awk -v f="$frac" -v seed="$seed" -v tsv="$tsv.tmp" '
        BEGIN { m = 2147483647; x = seed % (m - 1) + 1 }
        NR % 4 == 1 { x = (x * 16807) % m; keep = x / m < f; n++; k += keep }
        keep { print }
        END { print "pool_reads\t" n > tsv; print "sample_reads\t" k > tsv }' > "$out"
mv "$tsv.tmp" "$tsv"
