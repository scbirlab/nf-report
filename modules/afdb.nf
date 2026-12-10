process AFDBClusters {

    label 'med_mem'

    publishDir(
        "${params.outputs}/afdb",
        mode: 'copy',
    )

    input:
    path clusters
    path hits, stageAs: 'hits-??/*'
    path proteins

    output:
    path "clusters.tsv.gz"

    script:
    """
    set -euox pipefail

    duckdb -bail << 'EOF'

    SET threads = ${task.cpus};

    CREATE TEMP VIEW relevant_accessions AS
        SELECT DISTINCT
            ortholog_uniprot_id AS uniprot_id
        FROM read_csv(
            'hits-*/*.tsv.gz',
            delim = '\\t',
            header = true,
            all_varchar = true
        )
        WHERE 
            ortholog_uniprot_id IS NOT NULL

        UNION

        SELECT DISTINCT
            target_protein_afdb_uniprot_id AS uniprot_id
        FROM read_csv(
            '${proteins}',
            delim = '\\t',
            header = true,
            all_varchar = true
        )
        WHERE
            target_protein_afdb_uniprot_id IS NOT NULL;

    CREATE TEMP VIEW membership AS
        SELECT DISTINCT
            uniprot_id,
            cluster_id
        FROM read_csv(
            '${clusters}',
            delim = '\\t',
            header = false,
            auto_detect = false,
            columns = {
                'uniprot_id': 'VARCHAR',
                'cluster_id': 'VARCHAR',
                'taxon_id': 'BIGINT'
            }
        )
        SEMI JOIN relevant_accessions
            USING (uniprot_id);

    -- Verify that every retained accession has exactly one cluster.
    SELECT CASE
        WHEN count(*) = 0 THEN 1
        ELSE error('Invalid or ambiguous AFDB cluster membership')
        END
    FROM (
        SELECT uniprot_id
        FROM membership
        GROUP BY uniprot_id
        HAVING count(*) != 1 OR count(cluster_id) != 1
    );

    COPY (
        SELECT *
        FROM membership
        ORDER BY uniprot_id
    ) TO 'clusters.tsv.gz' (
        HEADER,
        DELIMITER '\\t',
        COMPRESSION GZIP
    );

    EOF

    """
}