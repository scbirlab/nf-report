COPY (

    SELECT

        getvariable('taxon_id')
            AS ortholog_taxon_id,

        getvariable('plan_digest')
            AS plan_digest,

        getvariable('sql_digest')
            AS sql_digest,

        TRUE
            AS search_task_succeeded,

        getvariable('diamond_max_hits')::BIGINT
            AS diamond_max_hits,

        getvariable('interactions_enabled')::BOOLEAN
            AS interactions_supplied,

        getvariable('essentiality_enabled')::BOOLEAN
            AS essentiality_supplied,

        (
            SELECT COUNT(*)
            FROM essentiality
        ) AS n_essentiality_annotations,

        (
            SELECT COUNT(*)
            FROM essentiality
            WHERE ortholog_is_essential IS NOT NULL
        ) AS n_resolved_essentiality_annotations,

        COUNT(*)
            AS n_component_records,

        COUNT(*) FILTER (
            WHERE target_protein_in_search::BOOLEAN
        ) AS n_component_records_searched,

        COUNT(
            DISTINCT target_protein_search_id
        ) FILTER (
            WHERE target_protein_in_search::BOOLEAN
        ) AS n_search_sequences,

        'observed_lower_bounds'
            AS count_semantics,

        'not_interpretable_as_absence'
            AS missing_row_semantics

    FROM read_csv(
        'target-protein-search-manifest.tsv.gz',
        delim = '\t',
        header = true,
        all_varchar = true
    )

) TO 'features/partition.tsv' (
    FORMAT CSV,
    HEADER,
    DELIMITER '\t'
);
