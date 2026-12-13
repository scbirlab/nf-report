CREATE TEMP VIEW interactions AS

SELECT *
FROM read_parquet('interactions/**/*.parquet', hive_partitioning = true);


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
    i.* EXCLUDE (target_chembl_id, molecule_parent_chembl_id, target_bucket)

FROM interactions AS i

JOIN target_routes AS t
    USING (target_chembl_id);


CREATE TEMP VIEW molecules AS

SELECT *
FROM read_parquet('molecules/**/*.parquet', hive_partitioning = true);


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


-- Guard against a mismatched bucket count or a mispartitioned dataset.
SELECT CASE WHEN EXISTS (
    SELECT 1 FROM interactions
    WHERE molecule_parent_chembl_id IS NULL
       OR molecule_bucket IS DISTINCT FROM
          (substr(molecule_parent_chembl_id, 7)::UBIGINT
           % getvariable('molecule_buckets'))::INTEGER
) THEN error('Invalid physical molecule bucket') ELSE true END;


-- Confirm that the physical parent assignment agrees with the hierarchy.
SELECT CASE WHEN EXISTS (
    SELECT 1 FROM interactions AS i
    JOIN molecule_hierarchy AS h USING (molecule_chembl_id)
    WHERE i.molecule_parent_chembl_id IS DISTINCT FROM h.molecule_parent_chembl_id
) THEN error('Inconsistent interaction parent identifiers') ELSE true END;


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
