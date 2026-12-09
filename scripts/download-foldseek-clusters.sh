#!/usr/bin/env bash

set -euox pipefail

OUTDIR=${1:-"."}
RETRIES=${2:-"5"}
ROOT_URL="https://steineggerlab.s3.us-east-1.amazonaws.com/afdb-cluster"
# URLS=(
#     v3/1-AFDBClusters-entryId_repId_taxId.tsv.gz
#     v3/5-allmembers-repId-entryId-cluFlag-taxId.tsv.gz
#     v3/6-all-vs-all-similarity-queryId_targetId_eValue-Dec16_2024.tsv.gz
#     v6/1-AFDBClusters-repId_entryId_cluFlag_taxId.tsv.gz
#     v6/5-allmembers-repId-entryId-cluFlag-taxId.tsv.gz
#     v6/6-all-vs-all-similarity-queryId_targetId_eValue.tsv.gz
# )
URLS=(
    v3/1-AFDBClusters-entryId_repId_taxId.tsv.gz
)

OUTDIR="$(readlink -f "$OUTDIR")"

for url in "${URLS[@]}"
do
    OUT_PATH="$OUTDIR"/"$url"
    if [ ! -f "$OUT_PATH" ]
    then
        mkdir -p "$(dirname "$OUT_PATH")"
        curl -fL "$ROOT_URL"/"$url" \
            --retry "$RETRIES" \
            --connect-timeout 15 \
            --speed-limit 100000 \
            --speed-time 5 \
            -o "$OUT_PATH"
    fi
done
