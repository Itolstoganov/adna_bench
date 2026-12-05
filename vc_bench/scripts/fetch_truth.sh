#!/usr/bin/env bash
# Download the Liang et al. 2025 all-sites VCFs (Zenodo archaic_vcf.tar.gz,
# 45 GB) and extract the CHM13 VCFs of the given samples in one pass:
#   OUTDIR/archaic_vcf/<sample_dir>/chm13/output_se.chm13.chr*.vcf.gz(.tbi)
#   OUTDIR/archaic_vcf.manifest.txt   full tar listing
# The download resumes (wget -c) and is md5-checked against the Zenodo API.
#
# Usage: fetch_truth.sh OUTDIR ZENODO_RECORD KEEP_ARCHIVE(0|1) SAMPLE_DIR...
set -euo pipefail
dir=$1 record=$2 keep=$3; shift 3
name=archaic_vcf.tar.gz
archive="$dir/$name"
mkdir -p "$dir"

read -r md5 url < <(curl -sfL --retry 5 "https://zenodo.org/api/records/$record" | python3 -I -c '
import json, sys
d = json.load(sys.stdin)
f = next(f for f in d["files"] if f["key"] == sys.argv[1])
print(f["checksum"].removeprefix("md5:"), f["links"]["self"])
' "$name")

if [[ ! -e "$archive.done" ]]; then
    wget -c -q --tries=20 --retry-connrefused -O "$archive" "$url"
    [[ "$(md5sum < "$archive" | cut -d' ' -f1)" == "$md5" ]] \
        || { echo "error: md5 mismatch for $archive; delete it and rerun" >&2; exit 1; }
    touch "$archive.done"
fi

patterns=()
for s in "$@"; do patterns+=("archaic_vcf/$s/chm13/*"); done
# one pass: list the archive (via a fifo) and extract the matches
fifo="$dir/.archaic_vcf.fifo"
rm -f "$fifo"; mkfifo "$fifo"
tar -t < "$fifo" > "$dir/archaic_vcf.manifest.txt.tmp" &
lister=$!
pigz -dc "$archive" | tee "$fifo" | tar -x -C "$dir" --wildcards "${patterns[@]}"
wait "$lister"
rm -f "$fifo"
mv "$dir/archaic_vcf.manifest.txt.tmp" "$dir/archaic_vcf.manifest.txt"

if [[ "$keep" == 0 ]]; then
    rm -f "$archive" "$archive.done"
fi
