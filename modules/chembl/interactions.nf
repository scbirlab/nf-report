process ChemblAssayCmpds {

    tag "v${chembl_version}: pChEMBL ≥ ${min_pchembl}"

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
    path "assays.parquet"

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
        FROM read_parquet(
            '${target_table}/**/*.parquet', 
            hive_partitioning=true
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
        ORDER BY
            molecule_chembl_id,
            target_chembl_id
    ) TO 'assays.parquet' (
        FORMAT PARQUET, 
        COMPRESSION ZSTD
    );
    EOF
    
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
    path "mechanisms.parquet"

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
        ORDER BY
            molecule_chembl_id,
            target_chembl_id
    ) TO 'mechanisms.parquet' (
        FORMAT PARQUET, 
        COMPRESSION ZSTD
    );
    EOF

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
    path chembl_db
    val molecule_buckets
    val target_buckets

    output:
    path "interactions"

    script:
    """
    set -euox pipefail

    mkdir -p duckdb
    duckdb -bail <<'EOF'

    SET threads = ${task.cpus};
    SET home_directory = 'duckdb';
    INSTALL sqlite;
    LOAD sqlite;
    ATTACH '${chembl_db}' AS chembl (TYPE sqlite, READ_ONLY);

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

        FROM read_parquet(
            '${assays}'
        )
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

        FROM read_parquet(
            '${mechanisms}'
        )
        GROUP BY
            target_chembl_id,
            molecule_chembl_id;
    
    CREATE TEMP TABLE summary AS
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
    ;

    CREATE TEMP TABLE hierarchy AS
        SELECT DISTINCT
            md.chembl_id AS molecule_chembl_id,
            COALESCE(p.chembl_id, md.chembl_id) AS molecule_parent_chembl_id
        FROM chembl.main.molecule_dictionary AS md
        LEFT JOIN chembl.main.molecule_hierarchy AS mh
            ON md.molregno = mh.molregno
        LEFT JOIN chembl.main.molecule_dictionary AS p
            ON p.molregno = mh.parent_molregno
        SEMI JOIN summary AS s ON md.chembl_id = s.molecule_chembl_id;

    SELECT CASE WHEN EXISTS (
        SELECT 1 FROM hierarchy GROUP BY molecule_chembl_id HAVING count(*) > 1
    ) OR EXISTS (
        SELECT 1 FROM summary ANTI JOIN hierarchy USING (molecule_chembl_id)
    ) OR EXISTS (
        SELECT 1 FROM summary
        WHERE target_chembl_id IS NULL OR molecule_chembl_id IS NULL
    ) THEN error('Invalid interaction keys or molecule hierarchy') ELSE true END;

    CREATE TEMP VIEW partitioned AS
        SELECT 
            s.*, 
            h.molecule_parent_chembl_id,
            (substr(h.molecule_parent_chembl_id, 7)::UBIGINT % ${molecule_buckets})::INTEGER AS molecule_bucket,
            (substr(s.target_chembl_id, 7)::UBIGINT % ${target_buckets})::INTEGER AS target_bucket
        FROM summary AS s 
        JOIN hierarchy AS h 
            USING (molecule_chembl_id);

    SET threads = 1;
    COPY (
        SELECT * FROM partitioned
        ORDER BY 
            molecule_bucket, 
            target_bucket, 
            molecule_parent_chembl_id,
            molecule_chembl_id, 
            target_chembl_id
    ) TO 'interactions' (
        FORMAT PARQUET, 
        COMPRESSION ZSTD,
        PARTITION_BY (molecule_bucket, target_bucket)
    );
    COPY (
        SELECT * EXCLUDE (molecule_bucket, target_bucket) 
        FROM partitioned 
            LIMIT 0
    ) TO 'empty.parquet' (
        FORMAT PARQUET, 
        COMPRESSION ZSTD
    );
    EOF

    mkdir -p interactions
    if ! find interactions -name '*.parquet' -print -quit | grep -q .; then
        mkdir -p interactions/molecule_bucket=0/target_bucket=0
        mv empty.parquet interactions/molecule_bucket=0/target_bucket=0/
    else
        rm empty.parquet
    fi

    rm -r duckdb
    
    """

}



