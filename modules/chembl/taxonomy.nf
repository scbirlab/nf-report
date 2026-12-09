process ChemblTargetTaxonomy {

    tag "v${chembl_version}"

    publishDir( 
        "${params.outputs}/taxonomy/chembl", 
        mode: 'copy',
        saveAs: { "${chembl_version}.${it}" },
    )
    
    input:
    val chembl_version
    path chembl_db

    output:
    path "taxon.tsv"

    script:
    """
    set -euxo pipefail

    echo "Using local ChEMBL SQLite DB: ${chembl_db}" >&2

    mkdir duckdb
    duckdb -bail << 'EOF'
    SET home_directory='duckdb';
    SET threads = ${task.cpus};

    INSTALL sqlite;
    LOAD sqlite;

    ATTACH '${chembl_db}' AS chembl (TYPE sqlite, READ_ONLY);
    USE chembl;

    COPY (
        SELECT DISTINCT
            tax_id AS target_taxon_id,
            l1     AS target_taxon_l1,
            l2     AS target_taxon_l2,
            l3     AS target_taxon_l3,
            
        FROM organism_class
        ORDER BY tax_id
    ) TO 'taxon.tsv' (
        HEADER, 
        DELIMITER '\\t'
    );
    EOF

    """

}

