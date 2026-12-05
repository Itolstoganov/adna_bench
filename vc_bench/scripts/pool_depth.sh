#!/usr/bin/env bash
# Depth of a read pool from its mapped random sample (bwa aln BAM):
#   depth = aligned (M/=/X) bases of primary reads with MAPQ >= MIN_MAPQ and
#           length >= 35 on chr1-22 / autosomal length, scaled by
#           pool_reads / sample_reads.
# pool_depth is rounded to 2 decimals: the test-read fractions are target
# depth / pool_depth.
#
# Usage: pool_depth.sh SAMPLE.bam POOL_READS.tsv REF.fa.fai MIN_MAPQ > OUT.tsv
set -euo pipefail
bam=$1 counts=$2 fai=$3 minq=$4
pool=$(awk '$1 == "pool_reads" {print $2}' "$counts")
samp=$(awk '$1 == "sample_reads" {print $2}' "$counts")
alen=$(awk '$1 ~ /^chr([1-9]|1[0-9]|2[0-2])$/ {s += $2} END {printf "%d", s}' "$fai")
samtools view -F 0x904 "$bam" | awk -v pool="$pool" -v samp="$samp" -v alen="$alen" -v minq="$minq" '
    { mq = $5; L = length($10); auto = ($3 ~ /^chr([1-9]|1[0-9]|2[0-2])$/) }
    mq >= 1 { m1++ }
    mq >= minq && L >= 35 {
        m25++
        if (auto) {
            c = $6; b = 0
            while (match(c, /[0-9]+[MIDNSHP=X]/)) {
                op = substr(c, RSTART + RLENGTH - 1, 1); len = substr(c, RSTART, RLENGTH - 1) + 0
                if (op == "M" || op == "=" || op == "X") b += len
                c = substr(c, RSTART + RLENGTH)
            }
            bases += b; ma++; lsum += L
        }
    }
    END {
        d = bases / alen
        printf "pool_reads\t%d\nsample_reads\t%d\n", pool, samp
        printf "frac_mapq1\t%.4f\nfrac_kept\t%.4f\nmean_len_kept\t%.1f\n", m1 / samp, m25 / samp, lsum / ma
        printf "sample_depth\t%.6f\npool_depth_exact\t%.6f\npool_depth\t%.2f\n", d, d * pool / samp, d * pool / samp
    }'
