#!/usr/bin/env bash
# Draw the test read sets of one run (library) file of a sample's pool.
#
# Every read gets one uniform draw per random stream (Park-Miller LCG, seed
# stream * 1000 + RUN_INDEX) and goes into every set (label, depth, stream)
# with u[stream] < depth / POOL_DEPTH (fraction printed with 8 decimals). Sets
# sharing a stream are nested (0.5x_r1 ⊂ 1x ⊂ 2x ⊂ 5x); replicates use their
# own streams. The draw is made before trimming, so all conditions contain the
# same molecules.
#
# Conditions:
#   untrimmed  reads as downloaded (MPI adapter-trimmed and merged), >= MIN_LEN
#   trimmed    TRIM bp removed from each end, >= MIN_LEN after trimming
#
# Writes OUT_DIR/<cond>/<label>/<run>.fastq.gz for every cond and set.
#
# Usage: draw_test_reads.sh RUN.fastq.gz RUN_INDEX POOL_DEPTH.tsv OUT_DIR
#            TRIM MIN_LEN "COND..." "LABEL:DEPTH:STREAM..."
set -euo pipefail
fq=$1 idx=$2 pd=$3 out=$4 trim=$5 minlen=$6 conds=$7 sets=$8
run=$(basename "$fq" .fastq.gz)
pool=$(awk '$1 == "pool_depth" {print $2}' "$pd")
[[ -n "$pool" ]] || { echo "error: no pool_depth in $pd" >&2; exit 1; }
spec=""
for s in $sets; do
    IFS=: read -r label depth stream <<< "$s"
    frac=$(awk -v d="$depth" -v p="$pool" 'BEGIN { printf "%.8f", d / p }')
    spec+="$label:$frac:$stream "
    for c in $conds; do mkdir -p "$out/$c/$label"; done
done
echo "$run (index $idx): pool depth ${pool}x -> $spec" >&2

pigz -dc "$fq" | awk -v idx="$idx" -v spec="$spec" -v conds="$conds" -v trim="$trim" \
    -v minlen="$minlen" -v out="$out" -v run="$run" '
    function lcg(i) { x[i] = (x[i] * 16807) % m; return x[i] / m }
    function path(c, l) { return "pigz -p 2 > " out "/" c "/" l "/" run ".fastq.gz" }
    BEGIN {
        m = 2147483647
        ns = split(spec, sp, " ")
        for (k = 1; k <= ns; k++) {
            split(sp[k], a, ":"); lab[k] = a[1]; f[k] = a[2]; st[k] = a[3]
            if (st[k] > nstream) nstream = st[k]
        }
        for (r = 1; r <= nstream; r++) x[r] = (r * 1000 + idx) % (m - 1) + 1
        nc = split(conds, cs, " ")
        for (j = 1; j <= nc; j++) if (cs[j] != "untrimmed" && cs[j] != "trimmed") {
            print "unknown condition " cs[j] > "/dev/stderr"; exit 1
        }
    }
    NR % 4 == 1 { h = $0; next }
    NR % 4 == 2 { s = $0; next }
    NR % 4 == 3 { next }
    {
        q = $0
        for (r = 1; r <= nstream; r++) u[r] = lcg(r)
        len = length(s)
        if (len < minlen) next
        tok = (len - 2 * trim >= minlen)
        if (tok) { st2 = substr(s, trim + 1, len - 2 * trim); qt = substr(q, trim + 1, len - 2 * trim) }
        for (k = 1; k <= ns; k++) if (u[st[k]] < f[k]) {
            for (j = 1; j <= nc; j++) {
                if (cs[j] == "untrimmed") print h "\n" s "\n+\n" q | path("untrimmed", lab[k])
                else if (tok) print h "\n" st2 "\n+\n" qt | path("trimmed", lab[k])
            }
        }
    }'
# a set no read fell into still gets an (empty) file
for s in $sets; do
    for c in $conds; do
        f="$out/$c/${s%%:*}/$run.fastq.gz"
        [[ -e "$f" ]] || pigz -c < /dev/null > "$f"
    done
done
