CREATE TEMP VIEW interactions AS

SELECT *
FROM read_csv(
    'interactions.tsv.gz',
    delim = '\t',
    header = true,
    nullstr = ['', 'NA'],
    types = {
        'molecule_chembl_id': 'VARCHAR',
        'target_chembl_id': 'VARCHAR',

        'interaction_is_mechanism': 'BOOLEAN',
        'interaction_mechanism_is_inhibitor': 'BOOLEAN',
        'interaction_from_assay': 'BOOLEAN',
        'interaction_from_binding_assay': 'BOOLEAN',
        'interaction_from_functional_assay': 'BOOLEAN',
        'interaction_is_confident_assay': 'BOOLEAN',

        'interaction_pchembl_max': 'DOUBLE',
        'interaction_pchembl_median': 'DOUBLE',
        'interaction_pchembl_confident_max': 'DOUBLE',
        'interaction_pchembl_direct_max': 'DOUBLE',
        'interaction_pchembl_confident_binding_max': 'DOUBLE',
        'interaction_pchembl_confident_functional_max': 'DOUBLE'
    }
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


CREATE TEMP VIEW molecules AS

SELECT *
FROM read_csv(
    'molecules.tsv.gz',
    delim = '\t',
    header = true,
    all_varchar = true,
    nullstr = ['', 'NA']
);


CREATE TEMP VIEW molecule_hierarchy AS

SELECT DISTINCT
    molecule_chembl_id,

    COALESCE(
        molecule_parent_chembl_id,
        molecule_chembl_id
    ) AS molecule_parent_chembl_id

FROM molecules;


-- Ensure every reported molecule maps to exactly one parent.

SELECT CASE

    WHEN EXISTS (

        SELECT 1
        FROM molecule_hierarchy
        GROUP BY molecule_chembl_id

        HAVING
            COUNT(*) > 1
            OR molecule_chembl_id IS NULL

    ) THEN error('Non-unique molecule hierarchy identifiers')

    ELSE TRUE

END;


-- Ensure no pharmacological interactions are lost
-- through missing molecule hierarchy records.
SELECT CASE

    WHEN EXISTS (

        SELECT 1
        FROM interactions

        ANTI JOIN molecule_hierarchy
            USING (molecule_chembl_id)

    ) THEN error('Interaction molecules missing from molecule hierarchy')

    ELSE TRUE

END;


CREATE TEMP VIEW molecule_parent_routes AS

SELECT
    m.*,
    h.molecule_parent_chembl_id

FROM molecule_routes AS m

JOIN molecule_hierarchy AS h
    USING (molecule_chembl_id);
