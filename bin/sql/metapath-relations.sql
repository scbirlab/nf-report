-- One successful bacterial proteome search per task.
-- Input table filenames are fixed by Nextflow staging.

CREATE TEMP TABLE targets AS

SELECT
    target_chembl_id,
    target_taxon_id::BIGINT AS target_taxon_id,
    target_type,
    target_is_mechanism::BOOLEAN AS target_is_mechanism

FROM read_csv(
    'targets.tsv.gz',
    delim = '\t',
    header = true,
    all_varchar = true,
    nullstr = ['', 'NA']
);


CREATE TEMP TABLE components AS

SELECT
    target_chembl_id,

    target_protein_component_id::BIGINT
        AS target_protein_component_id,

    target_protein_uniprot_id,
    target_protein_search_id,

    target_protein_taxon_id::BIGINT
        AS target_protein_taxon_id,

    target_protein_is_homologue::BOOLEAN
        AS target_protein_is_homologue

FROM read_csv(
    'components.tsv.gz',
    delim = '\t',
    header = true,
    all_varchar = true,
    nullstr = ['', 'NA']
);


-- Enforce the expected grains before joining.

SELECT CASE

    WHEN EXISTS (

        SELECT 1
        FROM targets
        GROUP BY target_chembl_id

        HAVING
            COUNT(*) > 1
            OR target_chembl_id IS NULL

    ) THEN error('Non-unique target identifiers')

    ELSE TRUE

END;


SELECT CASE

    WHEN EXISTS (

        SELECT 1
        FROM components

        GROUP BY
            target_chembl_id,
            target_protein_component_id

        HAVING
            COUNT(*) > 1
            OR target_chembl_id IS NULL
            OR target_protein_component_id IS NULL

    ) THEN error('Non-unique target-component identifiers')

    ELSE TRUE

END;


-- Materialise the narrow, typed alignment relation once.
-- Do not materialise the expanded molecule-to-ortholog routes.

CREATE TEMP TABLE alignments AS

SELECT
    target_protein_uniprot_id,
    target_protein_search_id,
    ortholog_uniprot_id,

    getvariable('taxon_id')::BIGINT
        AS ortholog_taxon_id,

    target_taxon_id::BIGINT
        AS target_taxon_id,

    target_protein_length::BIGINT
        AS target_protein_length,

    ortholog_length::BIGINT
        AS ortholog_length,

    orthology_identity::DOUBLE
        AS orthology_identity,

    orthology_bit_score::DOUBLE
        AS orthology_bit_score,

    orthology_raw_score::BIGINT
        AS orthology_raw_score,

    orthology_e_value::DOUBLE
        AS orthology_e_value,

    orthology_target_coverage::DOUBLE
        AS orthology_target_coverage,

    orthology_ortholog_coverage::DOUBLE
        AS orthology_ortholog_coverage,

    orthology_geometric_coverage::DOUBLE
        AS orthology_geometric_coverage,

    orthology_min_coverage::DOUBLE
        AS orthology_min_coverage,

    orthology_length_ratio::DOUBLE
        AS orthology_length_ratio,

    orthology_coverage_adjusted_identity::DOUBLE
        AS orthology_coverage_adjusted_identity,

    orthology_forward_rank::BIGINT
        AS orthology_forward_rank,

    orthology_reverse_rank::BIGINT
        AS orthology_reverse_rank,

    orthology_forward_relative_bit_score::DOUBLE
        AS orthology_forward_relative_bit_score,

    orthology_reverse_relative_bit_score::DOUBLE
        AS orthology_reverse_relative_bit_score,

    orthology_reverse_rank_uncertain::BOOLEAN
        AS orthology_reverse_rank_uncertain,

    orthology_forward_hit_limit_reached::BOOLEAN
        AS orthology_forward_hit_limit_reached,

    orthology_is_best_forward_hit::BOOLEAN
        AS orthology_is_best_forward_hit,

    orthology_is_pseudo_rbh::BOOLEAN
        AS orthology_is_pseudo_rbh,

    orthology_is_restricted_rbh::BOOLEAN
        AS orthology_is_restricted_rbh,

    orthology_pass_coverage::BOOLEAN
        AS orthology_pass_coverage,

    target_protein_afdb_cluster_id,
    ortholog_afdb_cluster_id,

    orthology_afdb_same_cluster::BOOLEAN
        AS orthology_afdb_same_cluster

FROM read_csv(
    'orthology.tsv.gz',
    delim = '\t',
    header = true,
    all_varchar = true,
    nullstr = ['', 'NA']
);


SELECT CASE

    WHEN EXISTS (

        SELECT 1
        FROM alignments

        GROUP BY
            target_protein_uniprot_id,
            target_taxon_id,
            ortholog_uniprot_id

        HAVING
            COUNT(*) > 1
            OR target_protein_uniprot_id IS NULL
            OR ortholog_uniprot_id IS NULL

    ) THEN error('Non-unique alignment identifiers')

    ELSE TRUE

END;


-- The essentiality relation is established by the execution
-- process. It is empty when annotations are not supplied.

CREATE TEMP VIEW target_protein_routes AS

SELECT
    a.*,
    e.ortholog_is_essential

FROM alignments AS a

LEFT JOIN essentiality AS e
    USING (
        ortholog_taxon_id,
        ortholog_uniprot_id
    );


-- Identify accessions required by ChEMBL targets for which
-- the source target taxon is unknown.

CREATE TEMP VIEW unknown_context_proteins AS

SELECT DISTINCT
    c.target_protein_uniprot_id

FROM components AS c

JOIN targets AS t
    USING (target_chembl_id)

WHERE
    t.target_taxon_id IS NULL
    AND c.target_protein_uniprot_id IS NOT NULL;


-- Retain known source-taxon contexts as-is.
--
-- Supply an unknown context only where needed. The sequence
-- evidence is preserved, but reverse-ranking evidence
-- must not be transferred from a known taxon.

CREATE TEMP VIEW contextual_alignments AS

SELECT *
FROM target_protein_routes
WHERE target_taxon_id IS NOT NULL

UNION ALL

SELECT * REPLACE (

    NULL::BIGINT
        AS target_taxon_id,

    NULL::BIGINT
        AS orthology_reverse_rank,

    NULL::DOUBLE
        AS orthology_reverse_relative_bit_score,

    NULL::BOOLEAN
        AS orthology_reverse_rank_uncertain,

    NULL::BOOLEAN
        AS orthology_is_pseudo_rbh,

    NULL::BOOLEAN
        AS orthology_is_restricted_rbh

)

FROM target_protein_routes

SEMI JOIN unknown_context_proteins
    USING (target_protein_uniprot_id)

QUALIFY ROW_NUMBER() OVER (

    PARTITION BY
        target_protein_uniprot_id,
        ortholog_taxon_id,
        ortholog_uniprot_id

    ORDER BY
        target_taxon_id ASC NULLS FIRST

) = 1;


-- Preserve the same source-taxonomic context used upstream
-- when calculating restricted RBH and pseudo-RBH.

CREATE TEMP VIEW target_routes AS

SELECT
    o.*,

    t.target_chembl_id,
    t.target_type,
    t.target_is_mechanism,

    c.target_protein_component_id,
    c.target_protein_taxon_id,
    c.target_protein_is_homologue

FROM targets AS t

JOIN components AS c
    USING (target_chembl_id)

JOIN contextual_alignments AS o

    ON c.target_protein_uniprot_id
        = o.target_protein_uniprot_id

    AND t.target_taxon_id
        IS NOT DISTINCT FROM o.target_taxon_id;
