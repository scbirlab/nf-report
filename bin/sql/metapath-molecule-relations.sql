CREATE TEMP TABLE interactions AS

SELECT
    molecule_chembl_id,
    target_chembl_id,

    interaction_is_mechanism::BOOLEAN
        AS interaction_is_mechanism,

    interaction_mechanism_is_inhibitor::BOOLEAN
        AS interaction_mechanism_is_inhibitor,

    interaction_from_assay::BOOLEAN
        AS interaction_from_assay,

    interaction_from_binding_assay::BOOLEAN
        AS interaction_from_binding_assay,

    interaction_from_functional_assay::BOOLEAN
        AS interaction_from_functional_assay,

    interaction_is_confident_assay::BOOLEAN
        AS interaction_is_confident_assay,

    interaction_assay_confidence_max::BIGINT
        AS interaction_assay_confidence_max,

    interaction_n_assays::BIGINT
        AS interaction_n_assays,

    interaction_n_activities::BIGINT
        AS interaction_n_activities,

    interaction_n_confident_activities::BIGINT
        AS interaction_n_confident_activities,

    interaction_pchembl_max::DOUBLE
        AS interaction_pchembl_max,

    interaction_pchembl_median::DOUBLE
        AS interaction_pchembl_median,

    interaction_pchembl_confident_max::DOUBLE
        AS interaction_pchembl_confident_max,

    interaction_pchembl_direct_max::DOUBLE
        AS interaction_pchembl_direct_max,

    interaction_pchembl_confident_binding_max::DOUBLE
        AS interaction_pchembl_confident_binding_max,

    interaction_pchembl_confident_functional_max::DOUBLE
        AS interaction_pchembl_confident_functional_max,

    interaction_mechanism_action_type,
    interaction_mechanism_of_action

FROM read_csv(
    'interactions.tsv.gz',
    delim = '\t',
    header = true,
    all_varchar = true,
    nullstr = ['', 'NA']
);


SELECT CASE

    WHEN EXISTS (

        SELECT 1
        FROM interactions

        GROUP BY
            molecule_chembl_id,
            target_chembl_id

        HAVING
            COUNT(*) > 1
            OR molecule_chembl_id IS NULL
            OR target_chembl_id IS NULL

    ) THEN error('Non-unique molecule-target identifiers')

    ELSE TRUE

END;


CREATE TEMP VIEW molecule_routes AS

SELECT
    t.*,
    i.* EXCLUDE (target_chembl_id)

FROM interactions AS i

JOIN target_routes AS t
    USING (target_chembl_id);
