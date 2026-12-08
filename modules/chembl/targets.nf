include { user_agent } from '../snippets.nf'

process FetchChemblTargets {

    tag "v${chembl_version}:${chembl_url}"

    publishDir( 
        "${params.outputs}/tables", 
        mode: 'copy',
        saveAs: { "${chembl_version}.${it}" },
    )
    
    input:
    val chembl_url
    val chembl_version
    path chembl_db

    output:
    tuple val( chembl_version ), path( "chembl_targets.tsv.gz" )

    script:
    if ( "${chembl_db}" == 'placeholder' ) {
        """
        set -euxo pipefail

        fetch_json() (
            local url="\$1"
            local tries=8
            local delay=2
            for i in \$(seq 1 \$tries)
            do
                if curl -sS --fail-with-body \
                   ${user_agent()} \\
                    -H 'Accept: application/json' \
                    -D headers.txt \
                    -o response.json \
                    --connect-timeout 10 --max-time 120 \
                    "\$url"
                then
                    head -c1 response.json | grep -q '[\\{[]' && return 0
                fi
                echo "WARN: attempt \$i failed for \$url" >&2
                sleep "\$((delay ** i))"
            done
            echo "ERROR: giving up on \$url" >&2
            return 1
        )

        parse_json () (
            jq -r '
                .targets[]
                | [
                    .tax_id, 
                    .organism,
                    .species_group_flag,
                    (
                        (
                            .target_components[0]
                            .target_component_synonyms
                            // empty
                        )
                        | map(select( .syn_type == "GENE_SYMBOL" ))
                        | first
                        | .component_synonym 
                        // "NA"
                    ), 
                    (
                        (
                            .target_components[0]
                            .target_component_synonyms
                            // empty
                        )
                        | map(select( .syn_type == "EC_NUMBER" ))
                        | first
                        | .component_synonym 
                        // "NA"
                    ), 
                    (
                        (.target_components[0].target_component_xrefs // empty) 
                        | map(select( .xref_src_db == "GoProcess" ))  
                        | map(.xref_id) | join(";") 
                        // "NA"
                    ),
                    (
                        (.target_components[0].target_component_xrefs // empty) 
                        | map(select( .xref_src_db == "GoProcess" ))  
                        | map(.xref_name) | join("; ") 
                        // "NA"
                    ),
                    .target_chembl_id, 
                    (.target_components[0].accession // "NA"), 
                    .pref_name
                ] 
                | @tsv
            '
        )

        root_url="${chembl_url}/chembl/api/data/target.json"
        query="target_type=SINGLE%20PROTEIN"
        init_url="\${root_url}?\${query}&limit=0"
        header=(target_taxon_id target_organism_name target_is_species_group target_gene_symbol target_ec_number target_go_process_id target_go_process_name target_chembl_id target_uniprot_id target_name)
        
        printf "\$(IFS=\$'\\t'; echo "\${header[*]}")\\n" \
        > chembl_targets.tsv

        # fetch_json writes response.json itself (-o) so a retry cannot append to a partial page,
        # and fails the task if retries run out or the body is not JSON
        check_page() {
            # next must be present and either null or a non-empty string, so a malformed page
            # cannot be mistaken for the last one
            jq -e '
                (.targets | type == "array")
                and (.page_meta | type == "object")
                and (.page_meta | has("next"))
                and (.page_meta.next == null or ((.page_meta.next | type == "string") and (.page_meta.next | length > 0)))
            ' response.json > /dev/null \
            || { echo "ERROR: unexpected ChEMBL target page" >&2; return 1; }
        }

        fetch_json "\${init_url}"
        check_page
        expected_total=\$(jq -r '.page_meta.total_count // empty' response.json)
        parse_json < response.json >> chembl_targets.tsv
        jq -r '.page_meta.next // "null"' < response.json > next_page.txt

        while [ "\$(cat next_page.txt)" != "null" ]
        do  
            [ -s next_page.txt ] || { echo "ERROR: empty next page URL" >&2; exit 1; }
            sleep 0.3
            fetch_json "${chembl_url}\$(cat next_page.txt)"
            check_page
            parse_json < response.json >> chembl_targets.tsv
            jq -r '.page_meta.next // "null"' < response.json > next_page.txt
        done    

        # completeness: one row per target, as many as ChEMBL says there are
        if [ -n "\$expected_total" ]
        then
            n_rows=\$(( \$(wc -l < chembl_targets.tsv) - 1 ))
            if [ "\$n_rows" -ne "\$expected_total" ]
            then
                echo "ERROR: retrieved \$n_rows targets but ChEMBL reports \$expected_total" >&2
                exit 1
            fi
        fi

        head -n1 chembl_targets.tsv \
        | cat - <(tail -n+2 chembl_targets.tsv | sort -u | sort -k1 ) \
        > chembl_targets-sorted.tsv
        
        mv chembl_targets-sorted.tsv chembl_targets.tsv
        gzip --best chembl_targets.tsv

        """
    }

    else {
        """
        set -euo pipefail

        echo "Using local ChEMBL SQLite DB: ${chembl_db}" >&2

        # DuckDB + SQLite extension query to reproduce the same columns as the API
        mkdir duckdb

        duckdb << 'EOF'
        SET home_directory='duckdb';
        INSTALL sqlite;
        LOAD sqlite;

        ATTACH '${chembl_db}' AS chembl (TYPE sqlite, READ_ONLY);
        USE chembl;

        /*
         * Output columns:
         *  target_taxon_id
         *  target_organism_name
         *  target_is_species_group
         *  target_chembl_id
         *  target_name
         *  target_type
         *  target_is_mechanism
         */

        COPY (
            SELECT
                td.tax_id             AS target_taxon_id,
                td.organism           AS target_organism_name,
                td.species_group_flag AS target_is_species_group,
                td.chembl_id          AS target_chembl_id,
                td.pref_name          AS target_name,
                td.target_type        AS target_type,
                EXISTS (
                    SELECT 1
                    FROM drug_mechanism AS dm
                    WHERE dm.tid = td.tid
                        AND dm.direct_interaction = 1
                        AND dm.molecular_mechanism = 1
                ) AS target_is_mechanism

            FROM target_dictionary AS td

            JOIN target_type AS tt
                ON td.target_type = tt.target_type

            WHERE tt.parent_type = 'PROTEIN'

            ORDER BY
                td.tax_id,
                td.chembl_id

        ) TO 'chembl_targets.tsv' (HEADER, DELIMITER '\\t');
        EOF

        gzip --best chembl_targets.tsv
        rm -r duckdb

        """
    }

}


process FetchChemblProteins {

    tag "v${chembl_version}:${chembl_url}"

    publishDir( 
        "${params.outputs}/tables", 
        mode: 'copy',
        saveAs: { "${chembl_version}.${it}" },
    )
    
    input:
    val chembl_url
    val chembl_version
    path chembl_db

    output:
    tuple val( chembl_version ), path( "chembl_proteins.tsv.gz" )

    script:
    if ( "${chembl_db}" == 'placeholder' ) {
        """
        set -euxo pipefail

        fetch_json() (
            local url="\$1"
            local tries=8
            local delay=2
            for i in \$(seq 1 \$tries)
            do
                if curl -sS --fail-with-body \
                   ${user_agent()} \\
                    -H 'Accept: application/json' \
                    -D headers.txt \
                    -o response.json \
                    --connect-timeout 10 --max-time 120 \
                    "\$url"
                then
                    head -c1 response.json | grep -q '[\\{[]' && return 0
                fi
                echo "WARN: attempt \$i failed for \$url" >&2
                sleep "\$((delay ** i))"
            done
            echo "ERROR: giving up on \$url" >&2
            return 1
        )

        parse_json () (
            jq -r '
                .targets[]
                | [
                    .tax_id, 
                    .organism,
                    .species_group_flag,
                    (
                        (
                            .target_components[0]
                            .target_component_synonyms
                            // empty
                        )
                        | map(select( .syn_type == "GENE_SYMBOL" ))
                        | first
                        | .component_synonym 
                        // "NA"
                    ), 
                    (
                        (
                            .target_components[0]
                            .target_component_synonyms
                            // empty
                        )
                        | map(select( .syn_type == "EC_NUMBER" ))
                        | first
                        | .component_synonym 
                        // "NA"
                    ), 
                    (
                        (.target_components[0].target_component_xrefs // empty) 
                        | map(select( .xref_src_db == "GoProcess" ))  
                        | map(.xref_id) | join(";") 
                        // "NA"
                    ),
                    (
                        (.target_components[0].target_component_xrefs // empty) 
                        | map(select( .xref_src_db == "GoProcess" ))  
                        | map(.xref_name) | join("; ") 
                        // "NA"
                    ),
                    .target_chembl_id, 
                    (.target_components[0].accession // "NA"), 
                    .pref_name
                ] 
                | @tsv
            '
        )

        root_url="${chembl_url}/chembl/api/data/target.json"
        query="target_type=SINGLE%20PROTEIN"
        init_url="\${root_url}?\${query}&limit=0"
        header=(target_taxon_id target_organism_name target_is_species_group target_gene_symbol target_ec_number target_go_process_id target_go_process_name target_chembl_id target_uniprot_id target_name)
        
        printf "\$(IFS=\$'\\t'; echo "\${header[*]}")\\n" \
        > chembl_proteins.tsv

        # fetch_json writes response.json itself (-o) so a retry cannot append to a partial page,
        # and fails the task if retries run out or the body is not JSON
        check_page() {
            # next must be present and either null or a non-empty string, so a malformed page
            # cannot be mistaken for the last one
            jq -e '
                (.targets | type == "array")
                and (.page_meta | type == "object")
                and (.page_meta | has("next"))
                and (.page_meta.next == null or ((.page_meta.next | type == "string") and (.page_meta.next | length > 0)))
            ' response.json > /dev/null \
            || { echo "ERROR: unexpected ChEMBL target page" >&2; return 1; }
        }

        fetch_json "\${init_url}"
        check_page
        expected_total=\$(jq -r '.page_meta.total_count // empty' response.json)
        parse_json < response.json >> chembl_proteins.tsv
        jq -r '.page_meta.next // "null"' < response.json > next_page.txt

        while [ "\$(cat next_page.txt)" != "null" ]
        do  
            [ -s next_page.txt ] || { echo "ERROR: empty next page URL" >&2; exit 1; }
            sleep 0.3
            fetch_json "${chembl_url}\$(cat next_page.txt)"
            check_page
            parse_json < response.json >> chembl_proteins.tsv
            jq -r '.page_meta.next // "null"' < response.json > next_page.txt
        done    

        # completeness: one row per target, as many as ChEMBL says there are
        if [ -n "\$expected_total" ]
        then
            n_rows=\$(( \$(wc -l < chembl_proteins.tsv) - 1 ))
            if [ "\$n_rows" -ne "\$expected_total" ]
            then
                echo "ERROR: retrieved \$n_rows targets but ChEMBL reports \$expected_total" >&2
                exit 1
            fi
        fi

        head -n1 chembl_proteins.tsv \
        | cat - <(tail -n+2 chembl_targets.tsv | sort -u | sort -k1 ) \
        > chembl_proteins-sorted.tsv
        
        mv chembl_targets-sorted.tsv chembl_proteins.tsv
        gzip --best chembl_proteins.tsv

        """
    }

    else {
        """
        set -euo pipefail

        echo "Using local ChEMBL SQLite DB: ${chembl_db}" >&2

        # DuckDB + SQLite extension query to reproduce the same columns as the API
        mkdir duckdb

        duckdb << 'EOF'
        SET home_directory='duckdb';
        INSTALL sqlite;
        LOAD sqlite;

        ATTACH '${chembl_db}' AS chembl (TYPE sqlite, READ_ONLY);
        USE chembl;

        /*
         * Output columns:
         *  target_protein_component_id
         *  target_chembl_id
         *  target_protein_uniprot_id
         *  target_protein_is_homologue
         *  target_protein_taxon_id
         *  target_protein_organism_name
         *  target_protein_sequence
         *  target_protein_gene_symbol(s)
         *  target_protein_ec_number(s)
         *  target_protein_go_process_ids
         *  target_protein_go_process_names
         */

        COPY (
            WITH synonyms AS (
                SELECT
                    component_id,

                    min(component_synonym) FILTER (
                        WHERE syn_type = 'GENE_SYMBOL'
                    ) AS target_protein_gene_symbol,

                    string_agg(
                        DISTINCT component_synonym, ';'
                        ORDER BY component_synonym
                    ) FILTER (
                        WHERE syn_type = 'GENE_SYMBOL'
                    ) AS target_protein_gene_symbols,

                    min(component_synonym) FILTER (
                        WHERE syn_type = 'EC_NUMBER'
                    ) AS target_protein_ec_number,

                    string_agg(
                        DISTINCT component_synonym, ';'
                        ORDER BY component_synonym
                    ) FILTER (
                        WHERE syn_type = 'EC_NUMBER'
                    ) AS target_protein_ec_numbers

                FROM component_synonyms

                WHERE syn_type IN (
                    'GENE_SYMBOL',
                    'EC_NUMBER'
                )

                GROUP BY component_id
            ),

            go_processes AS (
                SELECT
                    component_id,

                    string_agg(
                        go_id, ';'
                        ORDER BY go_id, pref_name
                    ) AS target_protein_go_process_ids,

                    string_agg(
                        COALESCE(pref_name, ''), ';'
                        ORDER BY go_id, pref_name
                    ) AS target_protein_go_process_names

                FROM (
                    SELECT DISTINCT
                        cgo.component_id,
                        gc.go_id,
                        gc.pref_name

                    FROM component_go AS cgo

                    JOIN go_classification AS gc
                        ON cgo.go_id = gc.go_id

                    WHERE gc.aspect = 'P'
                ) AS annotations

                GROUP BY component_id
            )

            SELECT
                tc.component_id AS target_protein_component_id,
                td.chembl_id    AS target_chembl_id,
                cs.accession    AS target_protein_uniprot_id,
                tc.homologue    AS target_protein_is_homologue,
                cs.tax_id       AS target_protein_taxon_id,
                cs.organism     AS target_protein_organism_name,

                s.target_protein_gene_symbol,
                s.target_protein_gene_symbols,

                s.target_protein_ec_number,
                s.target_protein_ec_numbers,

                g.target_protein_go_process_ids,
                g.target_protein_go_process_names,
                
                cs.sequence     AS target_protein_sequence

            FROM target_dictionary AS td

            JOIN target_type AS tt
                ON td.target_type = tt.target_type

            JOIN target_components AS tc
                ON td.tid = tc.tid

            JOIN component_sequences AS cs
                ON tc.component_id = cs.component_id

            LEFT JOIN synonyms AS s
                ON tc.component_id = s.component_id

            LEFT JOIN go_processes AS g
                ON tc.component_id = g.component_id

            WHERE tt.parent_type = 'PROTEIN'

            ORDER BY
                td.chembl_id,
                tc.component_id

        ) TO 'chembl_proteins.tsv' (HEADER, DELIMITER '\t');
        EOF

        gzip --best chembl_proteins.tsv
        rm -r duckdb

        """
    }

}
