include { user_agent } from '../snippets.nf'

process ChemblTargetTaxonomy {

    tag "v${chembl_version}"

    publishDir( 
        "${params.outputs}/taxonomy/chembl", 
        mode: 'copy',
        saveAs: { "${chembl_version}.${it}" }
    )
    
    input:
    val chembl_url
    val chembl_version
    path chembl_db

    output:
    path "taxon.tsv"

    script:
    if ( "${chembl_db}" == 'placeholder' ) {
        """
        set -euxo pipefail

        # Retry on transient failures (rate limits, 5xx, HTML error pages)
        # and only accept responses that look like JSON.
        fetch_json() (
            local url="\$1"
            local outfile="\$2"
            local tries=8
            local delay=2
            for i in \$(seq 1 \$tries)
            do
                if curl -sS --fail-with-body \
                    ${user_agent()} \\
                    -H 'Accept: application/json' \
                    -o "\$outfile" \
                    --connect-timeout 10 --max-time 120 \
                    "\$url"
                then
                    if head -c1 "\$outfile" | grep -q '[{[]'
                    then
                        return 0
                    fi
                fi
                echo "[WARN] Attempt \$i failed for \$url" >&2
                head -c 500 "\$outfile" >&2 || true
                sleep "\$((delay ** i))"
            done
            echo "ERROR: giving up on \$url" >&2
            return 1
        )

        parse_json () (
            jq -r '.organisms[] | [.tax_id, .l1, .l2, .l3] | @tsv'
        )

        OUTFILE=taxon.tsv

        root_url="${chembl_url}/chembl/api/data/organism.json"
        url="\$root_url"'?limit=0'
        fetch_json "\$url" init_response.json

        header=(target_taxon_id target_taxon_l1 target_taxon_l2 target_taxon_l3)

        printf "\$(IFS=\$'\\t'; echo "\${header[*]}")\\n" \
        > "\$OUTFILE"

        parse_json < init_response.json >> "\$OUTFILE"
        jq -r '.page_meta.next' < init_response.json > next_page.txt

        while [ "\$(cat next_page.txt)" != "null" ]
        do
            sleep 0.3
            fetch_json "${chembl_url}\$(cat next_page.txt)" new_response.json
            parse_json < new_response.json >> "\$OUTFILE"
            jq -r '.page_meta.next' < new_response.json > next_page.txt
        done

        TEMP=\$(basename "\$OUTFILE" .tsv)-sorted.tsv
        head -n1 "\$OUTFILE" | cat - <(tail -n+2 "\$OUTFILE" | sort -u) > "\$TEMP" \
        && mv "\$TEMP" "\$OUTFILE"

        """
    }
    else {
        """
        set -euo pipefail

        OUTFILE=taxon.tsv
        echo "Using local ChEMBL SQLite DB: ${chembl_db}" >&2

        mkdir duckdb
        duckdb <<EOF
        SET home_directory='duckdb';

        INSTALL sqlite;
        LOAD sqlite;

        ATTACH '${chembl_db}' AS chembl (TYPE sqlite, READ_ONLY);
        USE chembl;

        COPY (
            SELECT DISTINCT
                tax_id AS target_taxon_id,
                l1     AS target_taxon_l1,
                l2     AS target_taxon_l2,
                l3     AS target_taxon_l3
            FROM organism_class
            ORDER BY tax_id
        ) TO 'taxon.tsv' (HEADER, DELIMITER '\\t');
        EOF

        TEMP=\$(basename "\$OUTFILE" .tsv)-sorted.tsv
        head -n1 "\$OUTFILE" | cat - <(tail -n+2 "\$OUTFILE" | sort -u) > "\$TEMP" \
        && mv "\$TEMP" "\$OUTFILE"

        """

    }

}

