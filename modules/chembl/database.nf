// Read release metadata from the staged local database
process ChemblDatabaseInfo {

    tag "${chembl_db}"

    publishDir(
        "${params.outputs}/info",
        mode: 'copy',
    )

    input:
    path chembl_db

    output:
    env 'VERSION', emit: version
    path 'chembl_metadata.json', emit: info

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

    CREATE TEMP TABLE release AS
        SELECT name, creation_date, comments
            FROM version
            WHERE regexp_full_match(
                name,
                'ChEMBL_([0-9]+([._][0-9]+)*|FIXTURE)',
                'i'
            );

    SELECT
        CASE
            WHEN count(*) = 1 THEN first(name)
            ELSE error('Expected exactly one ChEMBL release')
        END
    FROM release;

    COPY (
        SELECT
            name AS chembl_db_version,
            creation_date,
            comments,
            'sqlite:version.name' AS version_source
        FROM release
    ) TO 'chembl_metadata.json' (FORMAT JSON);

    EOF

    VERSION=\$(jq -r '.chembl_db_version' chembl_metadata.json)
    
    """
}
