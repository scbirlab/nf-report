process ChemblTox {

    tag "v${chembl_version}:${cell_ids[0]}...${cell_ids[-1]}"

    publishDir( 
        "${params.outputs}/toxicity", 
        mode: 'copy',
        saveAs: { "${chembl_version}.${it}" },
    )

    input:
    val cell_ids
    val chembl_version
    path chembl_db

    output:
    path "chembl_tox.tsv.gz", emit: main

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

    -- 1) All cell line assays matching the requested cell_ids
    CREATE TEMP VIEW chembl_assays AS
        SELECT DISTINCT
            a.cell_id          AS cell_chembl_id,
            a.assay_cell_type  AS cell_type,
            a.chembl_id        AS assay_chembl_id,
            a.assay_type       AS assay_type
        FROM assays a
        LEFT JOIN cell_dictionary cd
            ON a.cell_id = cd.cell_id
        WHERE
            a.assay_cell_type IN (
                ${cell_ids.collect { "'${it}'" }.join(',')}
            )
        AND a.assay_type IN ('F','T','A')
        AND a.cell_id IS NOT NULL;

    -- 2) All IC50/CC50 activities for those assays
    CREATE TEMP VIEW chembl_ic50 AS
        SELECT DISTINCT
            a.chembl_id         AS assay_chembl_id,
            a.assay_type        AS assay_type,
            a.confidence_score  AS assay_target_confidence_score,
            md.chembl_id         AS molecule_chembl_id,
            md.pref_name         AS molecule_name,
            cs.canonical_smiles  AS molecule_smiles,
            act.standard_type    AS assay_measurement_type,
            act.standard_value   AS assay_standard_value,
            act.standard_units   AS assay_units,
            act.pchembl_value   AS molecule_target_pchembl
        FROM activities act
        JOIN assays a               ON act.assay_id = a.assay_id
        JOIN chembl_assays ca       ON a.chembl_id  = ca.assay_chembl_id
        JOIN molecule_dictionary md ON act.molregno = md.molregno
        LEFT JOIN compound_structures cs
            ON act.molregno = cs.molregno
        WHERE
            act.standard_type IN ('IC50','CC50')
            AND COALESCE(act.potential_duplicate, 0) = 0
            AND act.standard_value >= 0
            AND act.standard_units = 'nM';

    -- 3) Mechanisms for molecules in those IC50 assays
    CREATE TEMP VIEW tox_targets AS
        WITH mech_raw AS (
            SELECT DISTINCT
                md.chembl_id             AS molecule_chembl_id,
                td.chembl_id             AS mech_target_chembl_id,
                td.target_type,
                td.tid                   AS mech_tid,
                mech.mechanism_of_action AS molecule_mechanism,
                di.max_phase_for_ind     AS molecule_max_phase
            FROM drug_mechanism mech
            JOIN molecule_dictionary md  ON mech.molregno = md.molregno
            LEFT JOIN drug_indication di      ON mech.molregno = di.molregno
            JOIN target_dictionary td    ON mech.tid = td.tid
            JOIN chembl_ic50 ci          ON md.chembl_id = ci.molecule_chembl_id
            WHERE mech.direct_interaction = 1
            AND mech.molecular_mechanism = 1
        )
        SELECT DISTINCT
            molecule_chembl_id,
            mech_target_chembl_id AS target_chembl_id,
            molecule_mechanism,
            molecule_max_phase
        FROM mech_raw
        WHERE target_type = 'SINGLE PROTEIN'

        UNION ALL

        SELECT DISTINCT
            mr.molecule_chembl_id,
            t_child.chembl_id     AS target_chembl_id,
            mr.molecule_mechanism,
            mr.molecule_max_phase
        FROM mech_raw mr
        JOIN target_relations tr     ON mr.mech_tid = tr.tid
        JOIN target_dictionary t_child
            ON tr.related_tid = t_child.tid
            AND t_child.target_type = 'SINGLE PROTEIN'
        WHERE mr.target_type IN ('PROTEIN COMPLEX', 'PROTEIN FAMILY',
                                'PROTEIN COMPLEX GROUP')
        AND tr.relationship = 'SUPERSET OF';

    -- 4) Ki / IC50 inhibition data for those molecule–target pairs
    CREATE TEMP VIEW inhibition AS
        SELECT DISTINCT
            md.chembl_id       AS molecule_chembl_id,
            t.chembl_id        AS target_chembl_id,
            act.standard_type  AS molecule_target_measurement,
            act.standard_value AS molecule_target_inhibition_value,
            act.standard_units AS molecule_target_inhibition_units
        FROM activities act
        JOIN molecule_dictionary md 
            ON act.molregno = md.molregno
        JOIN assays a            
            ON act.assay_id = a.assay_id
        JOIN target_dictionary t 
            ON a.tid = t.tid
        JOIN tox_targets tg
            ON md.chembl_id = tg.molecule_chembl_id
            AND t.chembl_id = tg.target_chembl_id
        WHERE
            a.assay_type = 'B'
            AND act.standard_type IN ('Ki','IC50')
            AND act.pchembl_value >= 0
            AND COALESCE(act.potential_duplicate, 0) = 0
            AND act.standard_units = 'nM';

    COPY (
        SELECT DISTINCT *
        FROM chembl_assays
        JOIN chembl_ic50 USING (assay_chembl_id)
        LEFT JOIN tox_targets USING (molecule_chembl_id)
        LEFT JOIN inhibition  USING (molecule_chembl_id, target_chembl_id)
    ) TO 'chembl_tox.tsv.gz' (
        HEADER, 
        DELIMITER '\\t',
        COMPRESSION GZIP
    );
    EOF

    """

}
