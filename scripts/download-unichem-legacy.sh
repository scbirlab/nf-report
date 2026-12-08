#!/usr/bin/env bash

set -euox pipefail

url="https://ftp.ebi.ac.uk/pub/databases/chembl/UniChem/legacy/wholeSourceMapping/src_id1"
outdir="assets/unichem"

mkdir -p "$outdir"

fetch() {
    curl -fsSL \
        --retry 10 \
        --retry-all-errors \
        --retry-max-time 600 \
        --connect-timeout 15 \
        --max-time 300 \
        "$@"
}

# Retrieve and cache the directory listing
if [ ! -s "$outdir/manifest.txt" ]; then

    fetch "$url/" -o "$outdir/index.html"

    grep -oE 'src1src[0-9]+\.txt\.gz' \
        "$outdir/index.html" \
        | sort -u \
        > "$outdir/manifest.txt.part"

    mv "$outdir/manifest.txt.part" "$outdir/manifest.txt"

fi

# Download each mapping
while read -r file
do
    dest="$outdir/$file"

    # Skip existing, valid downloads
    if [ -s "$dest" ] && gzip -t "$dest" 2>/dev/null; then
        echo "[SKIP] $file"
        continue
    fi

    echo "[DOWNLOAD] $file"

    fetch "$url/$file" -o "$dest.part"

    # Verify integrity before accepting the file
    gzip -t "$dest.part"
    mv "$dest.part" "$dest"

    sleep 0.5

done < "$outdir/manifest.txt"

echo "[DONE] All mappings downloaded"
