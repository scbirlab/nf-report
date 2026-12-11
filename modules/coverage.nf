process FindCoverageCutoff {

    label 'big_mem'

    publishDir(
        "${params.outputs}/orthology/coverage",
        mode: 'copy',
        pattern: 'coverage-cutoff*',
    )

    publishDir(
        "${params.outputs}/orthology/coverage",
        mode: 'copy',
        pattern: 'plots/**',
    )

    input:
    path tables, stageAs: 'ranked-????/*'
    path estimator
    path driver
    val fallback
    val max_pairs
    val make_plots

    output:
    path 'coverage-cutoff.txt', emit: cutoff
    path 'coverage-cutoff-method.csv', emit: metadata
    path 'plots/*', optional: true, emit: plots

    script:
    """
    set -euox pipefail

    duckdb -bail coverage.duckdb << 'EOF'

    SET threads = ${task.cpus};

    CREATE TEMP VIEW hits AS
    SELECT
            target_protein_search_id AS target_protein_uniprot_id,
            ortholog_uniprot_id,
            orthology_raw_score::BIGINT AS raw_score,
            orthology_identity::DOUBLE AS identity,
            orthology_target_coverage::DOUBLE AS target_coverage,
            orthology_ortholog_coverage::DOUBLE AS ortholog_coverage,
            orthology_is_best_forward_hit::BOOLEAN AS bh,
            orthology_is_restricted_rbh::BOOLEAN AS rbh,
            orthology_afdb_same_cluster::BOOLEAN AS afdb
        FROM read_csv(
            'ranked-*/*.tsv.gz',
            delim = '\\t',
            header = true,
            all_varchar = true
        );

    CREATE TABLE pairs AS
        SELECT
            target_protein_uniprot_id,
            ortholog_uniprot_id,
            raw_score,
            identity,
            target_coverage,
            ortholog_coverage,
            bool_or(bh) OVER pair AS bh,
            bool_or(rbh) OVER pair AS rbh,
            afdb
        FROM hits
        WINDOW pair AS (
            PARTITION BY
                target_protein_uniprot_id,
                ortholog_uniprot_id
        )
        QUALIFY row_number() OVER (
            PARTITION BY
                target_protein_uniprot_id,
                ortholog_uniprot_id
            ORDER BY
                raw_score DESC,
                target_coverage DESC,
                ortholog_coverage DESC,
                identity DESC
        ) = 1;

    SELECT CASE
        WHEN count(*) = 0 THEN 1
        ELSE error('Coverage values outside [0, 1]')
    END
    FROM pairs
    WHERE 
        target_coverage NOT BETWEEN 0 AND 1
        OR ortholog_coverage NOT BETWEEN 0 AND 1;

    COPY (
        SELECT
            count(*) AS n_pairs,
            count(target_coverage) AS n_valid_coverage,
            count(*) FILTER (WHERE bh) AS n_bh,
            count(*) FILTER (WHERE rbh) AS n_rbh,
            count(*) FILTER (WHERE afdb) AS n_afdb_same,
            count(*) FILTER (WHERE NOT afdb) AS n_afdb_different,
            count(*) FILTER (WHERE afdb IS NULL) AS n_afdb_unknown
        FROM pairs
    ) TO 'population.csv' (HEADER);

    COPY (
        SELECT *
        FROM pairs
        WHERE target_coverage IS NOT NULL
        ORDER BY
            hash(
                target_protein_uniprot_id,
                ortholog_uniprot_id
            ),
            target_protein_uniprot_id,
            ortholog_uniprot_id
        LIMIT ${max_pairs}
    ) TO 'coverage-sample.parquet' (
        FORMAT PARQUET,
        COMPRESSION ZSTD
    );

    EOF

    python "${driver}" \\
        coverage-sample.parquet \\
        population.csv \\
        "${fallback}" \\
        "${make_plots}"
    
    rm population.csv coverage-sample.parquet

    """
}


process AnnotateCoverage {

    tag "${id}"
    label 'med_mem'

    publishDir(
        "${params.outputs}/tables/orthology",
        mode: 'copy',
        saveAs: { "ortholog_taxon_id=${id}/${it}" }
    )

    input:
    tuple val( id) , path( table )
    path cutoff

    output:
    tuple val( id ), path( "orthology.tsv.gz" )

    script:
    """
    set -euo pipefail

    duckdb -bail << 'EOF'

    SET threads = ${task.cpus};

    COPY (
        SELECT
            h.*,
            h.orthology_target_coverage::DOUBLE >= (
                SELECT cutoff
                FROM read_csv(
                    '${cutoff}',
                    header = false,
                    columns = {'cutoff': 'DOUBLE'}
                )
            ) AS orthology_pass_coverage
        FROM read_csv(
            '${table}',
            delim = '\\t',
            header = true,
            all_varchar = true
        ) AS h
    ) TO 'orthology.tsv.gz' (
        HEADER,
        DELIMITER '\\t',
        COMPRESSION GZIP
    );

    EOF

    """
}
