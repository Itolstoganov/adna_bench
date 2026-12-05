#!/usr/bin/env bash
# Download one ENA run file, verify its md5 and Bernoulli-subsample it.
#
# The full file is downloaded to disk with wget -c, so dropped connections
# resume instead of restarting (streaming 20+ GB files from ENA in one
# connection rarely succeeds). A failed md5 discards the download and starts
# over, up to 3 times. The verified file is subsampled into DEST and deleted.
#
# Subsampling uses the Park-Miller LCG instead of awk's rand(): mawk ignores
# srand(seed) and reseeds from system entropy. Every file restarts the
# stream at SEED. All products stay below 2^53, so it is exact in any awk.
#
# Usage: fetch_ena.sh URL MD5 DEST FRACTION SEED
set -euo pipefail
url=$1 md5=$2 dest=$3 frac=$4 seed=$5
full="$dest.full"

got=""
for attempt in 1 2 3; do
    for try in $(seq 10); do
        wget -c -q --tries=20 --timeout=120 --waitretry=60 --retry-connrefused \
            -O "$full" "$url" && break
        echo "warning: wget failed for $url (try $try/10), resuming" >&2
        sleep 60
    done
    got=$(md5sum < "$full" | cut -d' ' -f1)
    [[ "$got" == "$md5" ]] && break
    rm -f "$full"
    echo "warning: md5 mismatch for $url (attempt $attempt/3)" >&2
done
[[ "$got" == "$md5" ]] || { echo "error: giving up on $url" >&2; exit 1; }

pigz -dc "$full" \
    | awk -v f="$frac" -v seed="$seed" '
        BEGIN { m = 2147483647; x = seed % (m - 1) + 1 }
        NR % 4 == 1 { x = (x * 16807) % m; keep = x / m < f }
        keep' \
    | pigz -p 4 > "$dest.tmp"
mv "$dest.tmp" "$dest"
rm -f "$full"
