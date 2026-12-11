process ChemblAssayCmpds {

    tag "v${chembl_version}: pChEMBL ≥ ${min_pchembl}"
    stageInMode 'link'

    publishDir( 
        "${params.outputs}/compounds",
        mode: 'copy',
        saveAs: { "${chembl_version}.${it}" },
    )
    
    input:
    path target_table
    val column
    val chembl_version
    path chembl_db
    val min_pchembl

    output:
    path "assays.tsv.gz"

    script:
    """
    set -euox pipefail

    echo "Using local ChEMBL SQLite DB: ${chembl_db}" >&2

    mkdir duckdb
    duckdb -bail << 'EOF'
    SET home_directory='duckdb';
    SET threads = ${task.cpus};

    INSTALL sqlite;
    LOAD sqlite;

    ATTACH '${chembl_db}' AS chembl (TYPE sqlite, READ_ONLY);
    USE chembl;
    CREATE TEMP VIEW targets AS
        SELECT 
            DISTINCT "${column}" AS target_chembl_id
        FROM read_csv(
            '${target_table}',
            delim = '\\t',
            header = true
        );
    COPY (
        SELECT DISTINCT
            td.chembl_id        AS target_chembl_id,
            md.chembl_id        AS molecule_chembl_id,
            act.activity_id     AS interaction_activity_id,
            a.chembl_id         AS interaction_assay_chembl_id,
            a.assay_type        AS interaction_assay_type,
            a.confidence_score  AS interaction_assay_target_confidence_score,
            act.pchembl_value   AS interaction_activity_pchembl
        FROM activities AS act
        JOIN assays AS a   
            ON act.assay_id = a.assay_id
        JOIN target_dictionary AS td   
            ON a.tid = td.tid
        JOIN temp.main.targets AS targets
            ON targets.target_chembl_id = td.chembl_id
        JOIN molecule_dictionary AS md
            ON act.molregno = md.molregno
        LEFT JOIN compound_structures AS cs
            ON md.molregno = cs.molregno
        WHERE
            a.assay_type IN ('F', 'B')
            AND act.pchembl_value >= ${min_pchembl}
            AND COALESCE(act.potential_duplicate, 0) = 0
    ) TO 'assays.tsv' (HEADER, DELIMITER '\\t');
    EOF

    gzip --best assays.tsv
    
    """

}


process ChemblMechanisms {

    tag "v${chembl_version}"
    stageInMode 'link'

    publishDir( 
        "${params.outputs}/compounds",
        mode: 'copy',
        saveAs: { "${chembl_version}.${it}" },
    )
    
    input:
    val chembl_version
    path chembl_db

    output:
    path "mechanisms.tsv.gz"

    script:
    """
    set -euox pipefail

    echo "Using local ChEMBL SQLite DB: ${chembl_db}" >&2

    mkdir duckdb
    duckdb -bail <<EOF
    SET home_directory='duckdb';

    INSTALL sqlite;
    LOAD sqlite;

    ATTACH '${chembl_db}' AS chembl (TYPE sqlite, READ_ONLY);
    USE chembl;
    COPY (
        SELECT DISTINCT
            td.chembl_id AS target_chembl_id,
            md.chembl_id AS molecule_chembl_id,
            mech.mec_id  AS interaction_mechanism_id,
            mech.action_type
                AS interaction_mechanism_action_type,
            mech.mechanism_of_action
                AS interaction_mechanism_of_action,
            mech.disease_efficacy
                AS interaction_mechanism_disease_efficacy
        FROM drug_mechanism AS mech
        JOIN target_dictionary AS td
            ON mech.tid = td.tid
        JOIN molecule_dictionary AS md
            ON mech.molregno = md.molregno
        WHERE
            mech.direct_interaction = 1
            AND mech.molecular_mechanism = 1
    ) TO 'mechanisms.tsv' (HEADER, DELIMITER '\\t');
    EOF

    gzip --best mechanisms.tsv

    rm -r duckdb
    
    """

}


process SummarizeInteractions {

    stageInMode 'link'

    publishDir( 
        "${params.outputs}/tables",
        mode: 'copy',
        saveAs: { "${it}" },
    )
    
    input:
    path assays
    path mechanisms

    output:
    path "interactions.tsv.gz"

    script:
    """
    set -euox pipefail

    duckdb -bail <<'EOF'

    SET threads = ${task.cpus};

    CREATE TEMP VIEW assay_summary AS
        SELECT
            target_chembl_id,
            molecule_chembl_id,

            TRUE AS interaction_from_assay,

            BOOL_OR(interaction_assay_type = 'B')
                AS interaction_from_binding_assay,

            BOOL_OR(interaction_assay_type = 'F')
                AS interaction_from_functional_assay,

            COUNT(DISTINCT interaction_assay_chembl_id)
                AS interaction_n_assays,

            COUNT(DISTINCT interaction_activity_id)
                AS interaction_n_activities,

            MAX(interaction_activity_pchembl)
                AS interaction_pchembl_max,

            MEDIAN(interaction_activity_pchembl)
                AS interaction_pchembl_median,

            MAX(interaction_assay_target_confidence_score)
                AS interaction_assay_confidence_max,

            COUNT(DISTINCT interaction_activity_id) FILTER (
                WHERE interaction_assay_target_confidence_score >= 6
            ) AS interaction_n_confident_activities,

            MAX(interaction_activity_pchembl) FILTER (
                WHERE interaction_assay_target_confidence_score >= 6
            ) AS interaction_pchembl_confident_max,

            MAX(interaction_activity_pchembl) FILTER (
                WHERE interaction_assay_target_confidence_score = 9
            ) AS interaction_pchembl_direct_max,

            MAX(interaction_activity_pchembl) FILTER (
                WHERE interaction_assay_type = 'B'
                    AND interaction_assay_target_confidence_score >= 6
            ) AS interaction_pchembl_confident_binding_max,

            MAX(interaction_activity_pchembl) FILTER (
                WHERE interaction_assay_type = 'F'
                    AND interaction_assay_target_confidence_score >= 6
            ) AS interaction_pchembl_confident_functional_max

        FROM read_csv('${assays}', delim = '\\t')
        GROUP BY
            target_chembl_id,
            molecule_chembl_id;

    CREATE TEMP VIEW mechanism_summary AS
        SELECT
            target_chembl_id,
            molecule_chembl_id,

            TRUE AS interaction_is_mechanism,

            BOOL_OR(interaction_mechanism_action_type IN ('INHIBITOR', 'ANTAGONIST'))
                AS interaction_mechanism_is_inhibitor,

            STRING_AGG(
                DISTINCT interaction_mechanism_action_type,
                ';' ORDER BY interaction_mechanism_action_type
            ) AS interaction_mechanism_action_type,

            STRING_AGG(
                DISTINCT interaction_mechanism_of_action,
                ';' ORDER BY interaction_mechanism_of_action
            ) AS interaction_mechanism_of_action

        FROM read_csv('${mechanisms}', delim = '\\t')
        GROUP BY
            target_chembl_id,
            molecule_chembl_id;
    
    COPY (
        SELECT
            COALESCE(a.target_chembl_id, m.target_chembl_id)
                AS target_chembl_id,

            COALESCE(a.molecule_chembl_id, m.molecule_chembl_id)
                AS molecule_chembl_id,

            COALESCE(a.interaction_from_assay, FALSE)
                AS interaction_from_assay,

            COALESCE(a.interaction_from_binding_assay, FALSE)
                AS interaction_from_binding_assay,

            COALESCE(a.interaction_from_functional_assay, FALSE)
                AS interaction_from_functional_assay,

            COALESCE(m.interaction_is_mechanism, FALSE)
                AS interaction_is_mechanism,

            COALESCE(a.interaction_n_assays, 0)
                AS interaction_n_assays,

            COALESCE(a.interaction_n_activities, 0)
                AS interaction_n_activities,

            a.interaction_pchembl_max,
            a.interaction_pchembl_median,
            a.interaction_assay_confidence_max,

            COALESCE(a.interaction_n_confident_activities, 0)
                AS interaction_n_confident_activities,

            COALESCE(a.interaction_n_confident_activities, 0) > 0
                AS interaction_is_confident_assay,

            a.interaction_pchembl_confident_max,
            a.interaction_pchembl_direct_max,
            a.interaction_pchembl_confident_binding_max,
            a.interaction_pchembl_confident_functional_max,

            m.interaction_mechanism_is_inhibitor,
            m.interaction_mechanism_action_type,
            m.interaction_mechanism_of_action

        FROM assay_summary AS a
        FULL OUTER JOIN mechanism_summary AS m
            ON 
                a.target_chembl_id = m.target_chembl_id
                AND a.molecule_chembl_id = m.molecule_chembl_id
    ) TO 'interactions.tsv.gz' (
        HEADER, 
        DELIMITER '\\t',
        COMPRESSION GZIP
    );
    EOF
    
    """

}



