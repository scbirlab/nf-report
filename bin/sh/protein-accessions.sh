#!/usr/bin/env bash

set -euox pipefail
export LC_ALL=C

API="https://rest.uniprot.org"

# Let Nextflow handle retries of transient failures.
request() {
    http=$(curl -sS \
        --retry 4 \
        --retry-connrefused \
        --retry-max-time 300 \
        --connect-timeout 20 \
        --max-time 180 \
        --compressed \
        -H 'Accept: application/json' \
        -H 'User-Agent: nf-report/target-proteins' \
        -D headers.txt \
        -o response.json \
        -w '%{http_code}' \
        "$@") || exit 35

    case "$http" in
        200|201|202|303|404|410)
            ;;
        400)
            cat response.json >&2

            if jq -e '
                .jobStatus == "ERROR"
                and any(.errors[]?; (.code | tostring) == "50")
            ' response.json >/dev/null 2>&1
            then
                echo "[WARN] UniProt mapping backend failed" >&2
                exit 35
            fi

            exit 1
            ;;
        408|429|5??)
            cat response.json >&2
            exit 35
            ;;
        *)
            echo "UniProt HTTP $http" >&2
            cat response.json >&2
            exit 1
            ;;
        esac
}

release() {
    awk '
        tolower($1) == "x-uniprot-release:" {
            gsub(/\r/, "", $2)
            value = $2
        }
        END { print value }
    ' headers.txt
}

# Only submit valid canonical UniProtKB accession formats.
pattern='([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})'

grep -Ex "$pattern" "$1" \
> requested.txt \
|| [[ $? == 1 ]]
sort -u -o requested.txt requested.txt

printf '%s\n' \
    $'target_protein_uniprot_id\ttarget_protein_current_uniprot_id\ttarget_protein_candidate_uniprot_ids\ttarget_protein_accession_status\t_current_sequence\t_current_taxon_id\ttarget_protein_uniprot_release' \
> accession-map.tsv

# Empty or entirely unsupported batches are legitimate.
[[ -s requested.txt ]] || exit 0

# Submit the mapping job.
request \
    --data 'from=UniProtKB_AC-ID' \
    --data 'to=UniProtKB' \
    --data-urlencode "ids=$(paste -sd, requested.txt)" \
    "$API/idmapping/run"

job=$(jq -er '.jobId' response.json)

# Wait for the asynchronous UniProt mapping job.
ready=false

for ((i=0; i<120; i++)); do

    request "$API/idmapping/status/$job"

    if [[ "$http" == 303 ]]; then
        ready=true
        break
    fi

    state=$(jq -r '
        .jobStatus //
        (if has("results") or has("failedIds")
         then "FINISHED" else "UNKNOWN" end)
    ' response.json)

    case "$state" in
        FINISHED)
            ready=true
            break
            ;;
        NEW|RUNNING)
            sleep 3
            ;;
        *)
            cat response.json >&2
            exit 35
            ;;
    esac

done

[[ "$ready" == true ]] || exit 35

# Download mapped entries, including their sequences and taxa.
request "$API/idmapping/uniprotkb/results/stream/$job?format=json"

[[ "$http" == 200 ]] || exit 35

jq -e '
    type == "object" and
    (has("results") or has("failedIds"))
' response.json > /dev/null

jq -r --arg release "$(release)" '
    (.results // [])
    | map(select(
        .to.entryType != "Inactive" and
        .to.primaryAccession != null
    ))
    | group_by(.from)[]
    | .[0].from as $original
    | map(.to)
    | unique_by(.primaryAccession) as $entries
    | ($entries | map(.primaryAccession)) as $ids
    | if ($entries | length) == 1 then
        [
            $original,
            $ids[0],
            $ids[0],
            (if $original == $ids[0]
             then "active" else "merged" end),
            $entries[0].sequence.value,
            $entries[0].organism.taxonId,
            $release
        ]
      else
        [
            $original,
            null,
            ($ids | join(";")),
            "demerged",
            null,
            null,
            $release
        ]
      end
    | @tsv
' response.json >> accession-map.tsv

# Inspect unmapped accessions individually.
# A failed mapping is not necessarily a deleted accession.
comm -23 requested.txt \
    <(tail -n +2 accession-map.tsv | cut -f1 | sort -u) \
> unresolved.txt

while IFS= read -r accession
do
    request -L "$API/uniprotkb/$accession.json"

    if [[ "$http" == 404 || "$http" == 410 ]]
    then
        printf '%s\t\t\tnot_found\t\t\t%s\n' \
            "$accession" "$(release)" \
            >> accession-map.tsv
        continue
    fi

    [[ "$http" == 200 ]] || exit 35

    jq -r \
        --arg original "$accession" \
        --arg release "$(release)" '

        if .entryType == "Inactive" then

            [
                $original,
                null,
                ((.inactiveReason.mergeDemergeTo // []) | join(";")),
                (.inactiveReason.inactiveReasonType | ascii_downcase),
                null,
                null,
                $release
            ]

        elif .primaryAccession != null then

            [
                $original,
                .primaryAccession,
                .primaryAccession,
                (if $original == .primaryAccession
                 then "active" else "merged" end),
                .sequence.value,
                .organism.taxonId,
                $release
            ]

        else
            error("Unexpected UniProt entry")
        end

        | @tsv

    ' response.json >> accession-map.tsv

done < unresolved.txt

# Check that every requested accession was represented exactly once.
diff requested.txt \
    <(tail -n +2 accession-map.tsv | cut -f1 | sort)
