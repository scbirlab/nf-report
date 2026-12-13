process FetchChemblTargets {

    publishDir "${params.outputs}/tables", mode: 'copy'

    tag "v${chembl_version}"
    
    input:
    val chembl_version
    path chembl_db
    val target_buckets

    output:
    tuple val( chembl_version ), path( "targets" )

    script:
    """
    set -euox pipefail

    echo "Using local ChEMBL SQLite DB: ${chembl_db}" >&2

    # Query the local ChEMBL SQLite database
    mkdir duckdb

    duckdb -bail << 'EOF'
    SET home_directory='duckdb';
    SET threads = ${task.cpus};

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
            td.tax_id::BIGINT               AS target_taxon_id,
            td.organism                     AS target_organism_name,
            td.species_group_flag::BOOLEAN  AS target_is_species_group,
            td.chembl_id                    AS target_chembl_id,
            td.pref_name                    AS target_name,
            td.target_type                  AS target_type,
            EXISTS (
                SELECT 1
                FROM drug_mechanism AS dm
                WHERE dm.tid = td.tid
                    AND dm.direct_interaction = 1
                    AND dm.molecular_mechanism = 1
            ) AS target_is_mechanism,
            (substr(td.chembl_id, 7)::UBIGINT % ${target_buckets})::INTEGER
                AS target_bucket

        FROM target_dictionary AS td

        JOIN target_type AS tt
            ON td.target_type = tt.target_type

        WHERE tt.parent_type = 'PROTEIN'

        ORDER BY
            target_bucket,
            td.chembl_id

    ) TO 'targets' (
        FORMAT PARQUET,
        COMPRESSION ZSTD,
        PARTITION_BY (target_bucket)
    );
    EOF

    rm -r duckdb

    """

}


process FetchChemblProteins {

    tag "v${chembl_version}"
    
    input:
    val chembl_version
    path chembl_db
    val target_buckets

    output:
    tuple val( chembl_version ), path( "proteins" )

    script:
    """
    set -euo pipefail

    echo "Using local ChEMBL SQLite DB: ${chembl_db}" >&2

    # Query the local ChEMBL SQLite database
    mkdir duckdb

    duckdb -bail << 'EOF'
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
            (substr(td.chembl_id, 7)::UBIGINT % ${target_buckets})::INTEGER
                AS target_bucket,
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
            target_bucket,
            target_chembl_id,
            tc.component_id

    ) TO 'proteins' (
        FORMAT PARQUET,
        COMPRESSION ZSTD,
        PARTITION_BY (target_bucket)
    );
    EOF

    rm -r duckdb

    """

}
