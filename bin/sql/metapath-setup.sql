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
    ortholog_taxon_id::BIGINT,
    ortholog_uniprot_id,
    ortholog_is_essential::BOOLEAN

FROM read_csv(
    'annotation/*',
    delim = '\t',
    header = true,
    all_varchar = true,
    nullstr = ['', 'NA']
)

WHERE
    ortholog_taxon_id::BIGINT
        = getvariable('taxon_id');


SET VARIABLE plan_digest = (

    SELECT split_part(content, chr(10), 1)
    FROM read_text('sql/plan-digest.txt')

);


SET VARIABLE sql_digest = (

    SELECT split_part(content, chr(10), 1)
    FROM read_text('sql/sql-digest.txt')

);
