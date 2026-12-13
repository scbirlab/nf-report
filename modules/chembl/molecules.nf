process MoleculeInfo {

    tag "v${chembl_version}"
    
    input:
    path table
    val column
    val chembl_version
    path chembl_db

    output:
    path "molecules.parquet"

    script:
    """
    set -euox pipefail

    echo "Using local ChEMBL SQLite DB: ${chembl_db}" >&2

    # Pull molecule metadata from local ChEMBL DB
    mkdir duckdb
    duckdb -bail :memory: << 'EOF'
    SET home_directory='duckdb';
    SET threads = ${task.cpus};

    INSTALL sqlite;
    LOAD sqlite;

    ATTACH '${chembl_db}' AS chembl (TYPE sqlite, READ_ONLY);
    USE chembl;
    
    CREATE TEMP VIEW molecules AS
        SELECT 
            DISTINCT "${column}" AS molecule_chembl_id
        FROM read_parquet(
            '${table}/**/*.parquet', 
            hive_partitioning=true
        )
        WHERE "${column}" IS NOT NULL;

    COPY (
        SELECT
            md.chembl_id          AS molecule_chembl_id,
            md.pref_name          AS molecule_name,
            cs.canonical_smiles   AS molecule_smiles,
            cs.standard_inchi_key AS molecule_inchikey,

            md_parent.chembl_id          AS molecule_parent_chembl_id,
            md_parent.pref_name          AS molecule_parent_name,
            cs_parent.canonical_smiles   AS molecule_parent_smiles,
            cs_parent.standard_inchi_key AS molecule_parent_inchikey,

            md.oral::BOOLEAN              AS molecule_is_oral,
            md.topical::BOOLEAN           AS molecule_is_topical,
            md.parenteral::BOOLEAN        AS molecule_is_parenteral,
            md.orphan::BOOLEAN            AS molecule_is_orphan,
            md.natural_product::BOOLEAN   AS molecule_is_natural_product,
            md.chemical_probe::BOOLEAN    AS molecule_is_chemical_probe,
            md.black_box_warning::BOOLEAN AS molecule_has_black_box,
            md.max_phase                  AS molecule_max_phase

        FROM molecule_dictionary AS md
        INNER JOIN molecules
            ON molecules.molecule_chembl_id = md.chembl_id
        LEFT JOIN compound_structures AS cs
            ON md.molregno = cs.molregno
        LEFT JOIN molecule_hierarchy AS mh
            ON mh.molregno = md.molregno
        LEFT JOIN molecule_dictionary AS md_parent
            ON md_parent.molregno = mh.parent_molregno
        LEFT JOIN compound_structures AS cs_parent
            ON cs_parent.molregno = mh.parent_molregno
        ORDER BY
            molecule_parent_chembl_id,
            md.chembl_id
    ) TO 'molecules.parquet' (
        FORMAT PARQUET,
        COMPRESSION ZSTD
    );
    EOF
    
    rm -r duckdb

    """

}
