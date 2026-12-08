include { user_agent } from '../snippets.nf'


process MoleculeInfo {

    tag "v${chembl_version}"
    stageInMode 'link'
    
    input:
    val table
    val column
    val chembl_url
    val chembl_version
    path chembl_db

    output:
    path "molecules.tsv.gz"

    script:
    if ( "${chembl_db}" == 'placeholder' ) {
        """
        set -euox pipefail
        
        parse_json () (
            jq -r '
                .molecules[] | [
                    .molecule_chembl_id, 
                    .pref_name, 
                    .molecule_structures.canonical_smiles, 
                    .molecule_structures.standard_inchi_key,
                    .oral, 
                    .topical, 
                    .parenteral, 
                    .orphan, 
                    .natural_product, 
                    .chemical_probe, 
                    .black_box_warning, 
                    .max_phase
                ] | @tsv' \
            | sort -u
        )

        root_url="${chembl_url}/chembl/api/data/molecule.json"
        query="" #molecule_chembl_id__in=${chembl_id.join(",")}"
        init_url="\$root_url"'?limit=0&'"\$query"
        
        header=(molecule_chembl_id molecule_name molecule_smiles molecule_inchikey is_oral is_topical is_parenteral is_orphan is_natural_product is_chemical_probe has_black_box max_phase)
        
        printf "\$(IFS=\$'\\t'; echo "\${header[*]}")\\n" \
        > molecules.tsv

        curl -s \\
            ${user_agent()} \\
            "\$init_url" \\
        > init_response.json
        jq -r '.page_meta.next' < init_response.json > next_page.txt
        parse_json < init_response.json >> molecules.tsv

        while [ "\$(cat next_page.txt)" != "null" ]
        do  
            sleep 0.3
            curl -s ${user_agent()} \\
                "${chembl_url}\$(cat next_page.txt)" \\
                > new_response.json
            parse_json < new_response.json >> molecules.tsv
            jq -r '.page_meta.next' < new_response.json > next_page.txt
        done

        head -n1 molecules.tsv | cat - <(tail -n+2 inhibitors.tsv | sort -u) > inhibitors-sorted.tsv
        mv molecules-sorted.tsv molecules.tsv
        gzip --best molecules.tsv
        
        """
    } 
    else {
        """
        set -euox pipefail

        echo "Using local ChEMBL SQLite DB: ${chembl_db}" >&2

        # Pull molecule metadata from local ChEMBL DB
        mkdir duckdb
        duckdb :memory: << EOF
        SET home_directory='duckdb';

        INSTALL sqlite;
        LOAD sqlite;

        ATTACH '${chembl_db}' AS chembl (TYPE sqlite, READ_ONLY);
        CREATE TEMP TABLE molecules AS
            SELECT 
                DISTINCT "${column}" AS molecule_chembl_id
            FROM read_csv(
                '${table}',
                delim = '\\t',
                header = true
            )
            WHERE "${column}" IS NOT NULL;
        USE chembl;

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
            INNER JOIN temp.main.molecules AS molecules
                ON molecules.molecule_chembl_id = md.chembl_id
            LEFT JOIN compound_structures AS cs
                ON md.molregno = cs.molregno
            LEFT JOIN molecule_hierarchy AS mh
                ON mh.molregno = md.molregno
            LEFT JOIN molecule_dictionary AS md_parent
                ON md_parent.molregno = mh.parent_molregno
            LEFT JOIN compound_structures AS cs_parent
                ON cs_parent.molregno = mh.parent_molregno
        ) TO 'molecules.tsv' (HEADER, DELIMITER '\\t');
        EOF

        gzip --best molecules.tsv
        rm -r duckdb

        """
    }


}
