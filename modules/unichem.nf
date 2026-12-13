process UniChemReferences {

    tag "${unichem_db}"

    publishDir(
        "${params.outputs}/compounds",
        mode: 'copy',
    )

    input:
    path table
    path unichem_db

    output:
    path "references.tsv.gz"

    script:
    """
    set -euox pipefail

    mkdir duckdb
    duckdb -bail :memory: << 'EOF'
    SET home_directory='duckdb';

    SET threads = ${task.cpus};

    CREATE TEMP VIEW entries AS 
        SELECT
            r.molecule_chembl_id,
            CAST(
                regexp_extract(
                    r.filename,
                    'src1src([0-9]+)[.]txt[.]gz',
                    1
                ) AS INTEGER
            ) AS unichem_source_id,
            r.unichem_source_compound_id

        FROM read_csv(
            '${unichem_db}/src1src*.txt.gz',
            delim = '\\t',
            header = false,
            skip = 1,
            auto_detect = false,
            quote = '',
            filename = true,
            columns = {
                'molecule_chembl_id': 'VARCHAR',
                'unichem_source_compound_id': 'VARCHAR'
            }
        ) AS r;

    CREATE TEMP VIEW sources AS
        SELECT
            unichem_source_id,
            unichem_source_name,
            unichem_source_is_vendor
        FROM read_csv(
            '${unichem_db}/sources.tsv',
            delim = '\\t',
            header = true
        );

    CREATE TEMP VIEW molecules AS
        SELECT DISTINCT molecule_chembl_id
        FROM (
            SELECT UNNEST([
                molecule_chembl_id,
                molecule_parent_chembl_id
            ]) AS molecule_chembl_id
            FROM read_parquet(
                '${table}',
                hive_partitioning = true
            )
        )
        WHERE molecule_chembl_id IS NOT NULL;

    COPY (
        SELECT DISTINCT
            entries.molecule_chembl_id AS molecule_chembl_id,
            entries.unichem_source_id AS unichem_source_id,
            s.unichem_source_name AS unichem_source_name,
            s.unichem_source_is_vendor AS unichem_source_is_vendor,
            entries.unichem_source_compound_id AS unichem_source_compound_id
        FROM entries
        SEMI JOIN molecules AS m
            USING (molecule_chembl_id)
        LEFT JOIN sources AS s
            ON s.unichem_source_id = entries.unichem_source_id
        WHERE entries.unichem_source_compound_id IS NOT NULL
        ORDER BY
            entries.molecule_chembl_id,
            entries.unichem_source_id,
            entries.unichem_source_compound_id

    ) TO 'references.tsv.gz' (
        HEADER,
        DELIMITER '\\t',
        COMPRESSION GZIP
    );

    EOF

    rm -r duckdb
    
    """

}


process VendorCounts {

    stageInMode 'link'

    publishDir(
        "${params.outputs}/tables",
        mode: 'copy',
    )

    input:
    path molecules, stageAs: 'input_table'
    path references
    val molecule_buckets

    output:
    path "molecules"

    script:
    """
    set -euox pipefail

    mkdir duckdb
    duckdb -bail :memory: << 'EOF'
    SET home_directory='duckdb';

    SET threads = ${task.cpus};

    CREATE TEMP VIEW molecules AS
        SELECT *
        FROM read_parquet(
            '${molecules}'
        );

    CREATE TEMP VIEW vendor_counts AS
        SELECT
            molecule_chembl_id,
            COUNT(DISTINCT unichem_source_id) AS n_sources,
            COUNT(*) AS n_references
        FROM read_csv(
            '${references}',
            delim = '\\t',
            header = true,
            all_varchar = true
        )
        WHERE unichem_source_is_vendor::BOOLEAN IS TRUE
        GROUP BY molecule_chembl_id;

    CREATE TEMP VIEW enriched AS
        SELECT
            m.*,

            COALESCE(v.n_sources, 0)
                AS molecule_n_vendor_sources,
            COALESCE(v.n_references, 0)
                AS molecule_n_vendor_references,

            CASE WHEN m.molecule_parent_chembl_id IS NOT NULL
                THEN COALESCE(p.n_sources, 0)
            END AS molecule_parent_n_vendor_sources,

            CASE WHEN m.molecule_parent_chembl_id IS NOT NULL
                THEN COALESCE(p.n_references, 0)
            END AS molecule_parent_n_vendor_references,

            (substr(coalesce(m.molecule_parent_chembl_id, m.molecule_chembl_id), 7)::UBIGINT % ${molecule_buckets})::INTEGER 
                AS molecule_bucket

        FROM molecules AS m

        LEFT JOIN vendor_counts AS v
            ON m.molecule_chembl_id = v.molecule_chembl_id

        LEFT JOIN vendor_counts AS p
            ON m.molecule_parent_chembl_id = p.molecule_chembl_id

    ;

    SET threads = 1;
    COPY (
        SELECT * FROM enriched
        ORDER BY 
            molecule_bucket, 
            coalesce(molecule_parent_chembl_id, molecule_chembl_id),
            molecule_chembl_id
    ) TO 'molecules' (
        FORMAT PARQUET, COMPRESSION ZSTD,
        PARTITION_BY (molecule_bucket)
    );
    COPY (
        SELECT * EXCLUDE (molecule_bucket) 
        FROM enriched 
            LIMIT 0
    ) TO 'empty.parquet' (
        FORMAT PARQUET, 
        COMPRESSION ZSTD
    );

    EOF

    mkdir -p molecules
    if ! find molecules -name '*.parquet' -print -quit | grep -q .; then
        mkdir -p molecules/molecule_bucket=0
        mv empty.parquet molecules/molecule_bucket=0/
    else
        rm empty.parquet
    fi

    rm -r duckdb

    """

}
