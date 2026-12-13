SET preserve_insertion_order = false;


CREATE TEMP TABLE essentiality (

    ortholog_taxon_id BIGINT,

    ortholog_uniprot_id VARCHAR,

    ortholog_is_essential BOOLEAN,

    PRIMARY KEY (
        ortholog_taxon_id,
        ortholog_uniprot_id
    )

);


INSERT INTO essentiality

SELECT
    COLUMNS('^(ortholog_)?taxon_id$')::BIGINT
        AS ortholog_taxon_id,,
    COLUMNS('^(ortholog_)?uniprot_id$')::VARCHAR
        AS ortholog_uniprot_id,
    COLUMNS('^(ortholog_)?is_essential$')::BOOLEAN
        AS ortholog_is_essential

FROM read_parquet(
    'annotation/**/*.parquet',
    hive_partitioning = true
)

WHERE
    COLUMNS('^(ortholog_)?taxon_id$')::BIGINT
        = getvariable('taxon_id');


SET VARIABLE plan_digest = (

    SELECT split_part(content, chr(10), 1)
    FROM read_text('sql/plan-digest.txt')

);


SET VARIABLE sql_digest = (

    SELECT split_part(content, chr(10), 1)
    FROM read_text('sql/sql-digest.txt')

);
