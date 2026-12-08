include { user_agent } from '../snippets.nf'


process ChemblAssayCmpds {

    tag "v${chembl_version}: pChEMBL ≥ ${min_pchembl}"
    stageInMode 'link'

    publishDir( 
        "${params.outputs}/compounds",
        mode: 'copy',
        saveAs: { "${it}" },
    )
    
    input:
    path target_table
    val column
    val chembl_url
    val chembl_version
    path chembl_db
    val min_pchembl

    output:
    path "assays.tsv.gz"

    script:
    if ( "${chembl_db}" == 'placeholder' ) {
        """
        set -euox pipefail

        fetch_json() (
            local url="\$1"
            local tries=8
            local delay=2
            for i in \$(seq 1 \$tries)
            do
                if curl -sS --fail-with-body \
                    ${user_agent()} \\
                    -H 'Accept: application/json' \
                    -D headers.txt \
                    -o response.json \
                    --connect-timeout 10 --max-time 120 \
                    "\$url"
                then
                    head -c1 response.json | grep -q '[\\{[]' && return 0
                fi
                echo "[WARN] Attempt \$i failed for \$url" >&2
                sleep "\$((delay ** i))"
            done
            echo "ERROR: giving up on \$url" >&2
            return 1
        )

        parse_assay () (
            jq -r '
                .assays[] | [
                    .assay_chembl_id, 
                    .assay_type,
                    .target_chembl_id,
                    .confidence_score
                ] | @tsv
            '
        )

        parse_activity () (
            jq -r '
                .activities[] | [
                    .target_tax_id, 
                    .target_organism, 
                    .target_chembl_id, 
                    .target_pref_name, 
                    .assay_chembl_id, 
                    .molecule_chembl_id, 
                    .molecule_pref_name, 
                    .canonical_smiles,
                    .pchembl_value
                ] | @tsv' \
            | sort -u
        )

        get_col_number () (
            head -n1 | tr \$'\\t' \$'\\n' | grep -nFw "\$1" | cut -d: -f1
        )

        # == Get assays
        root_url="${chembl_url}/chembl/api/data/assay.json"

        query="target_chembl_id__in=${target_ids.join(",")}&assay_type__in=F,B&confidence_score__gte=6"
        init_url="\${root_url}?\${query}&limit=0"

        header=(assay_chembl_id assay_type target_chembl_id assay_target_confidence_score)
        
        printf "\$(IFS=\$'\\t'; echo "\${header[*]}")\\n" \
        > chembl_assays.tsv

        fetch_json "\$init_url"
        jq -r '.page_meta.next' < response.json > next_page.txt
        parse_assay < response.json >> chembl_assays.tsv

        while [ "\$(cat next_page.txt)" != "null" ]
        do  
            fetch_json "${chembl_url}\$(cat next_page.txt)"
            parse_assay < response.json >> chembl_assays.tsv
            jq -r '.page_meta.next' < response.json > next_page.txt
        done    

        head -n1 chembl_assays.tsv \
        | cat - <(tail -n+2 chembl_assays.tsv | sort -u | sort -k1 ) \
        > chembl_assays-sorted.tsv \
        && mv chembl_assays-sorted.tsv chembl_assays.tsv


        # == Get activities
        root_url="${chembl_url}/chembl/api/data/activity.json"
        base_query="pchembl_value__gte=${min_pchembl}&potential_duplicate=0"

        header=(target_taxon_id target_organism_name target_chembl_id target_name assay_chembl_id molecule_chembl_id molecule_name molecule_smiles molecule_target_pchembl)
        
        printf "\$(IFS=\$'\\t'; echo "\${header[*]}")\\n" \
        > chembl_ic50.tsv
        
        assay_id_col=\$(get_col_number assay_chembl_id < chembl_assays.tsv)
        tail -n+2 chembl_assays.tsv | cut -f"\$assay_id_col" | sort -u |split -l 20 - 'ids_'
        for id_file in ids_*
        do
            [ -e "\$id_file" ] || continue
            ids=\$(tr \$'\\n' , < "\$id_file")
            query="assay_chembl_id__in=\${ids}"
            init_url="\${root_url}?\${base_query}&\${query}&limit=0"

            fetch_json "\${init_url}"
            parse_activity < response.json >> chembl_ic50.tsv
            jq -r '.page_meta.next' < response.json > next_page.txt

            while [ "\$(cat next_page.txt)" != "null" ]
            do  
                fetch_json "${chembl_url}\$(cat next_page.txt)"
                parse_activity < response.json >> chembl_ic50.tsv
                jq -r '.page_meta.next' < response.json > next_page.txt
            done    
        done

        python -c '
        import pandas as pd

        (
            pd.merge(
                pd.read_csv("chembl_assays.tsv", sep="\\t"),
                pd.read_csv("chembl_ic50.tsv", sep="\\t"),
                on=["assay_chembl_id", "target_chembl_id"],
            )
            .drop_duplicates()
            .to_csv("assays.tsv.gz", sep="\\t", index=False)
        )
        
        '

        """
    }
    else {
        """
        set -euo pipefail

        echo "Using local ChEMBL SQLite DB: ${chembl_db}" >&2

        mkdir duckdb
        duckdb <<EOF
        SET home_directory='duckdb';

        INSTALL sqlite;
        LOAD sqlite;

        ATTACH '${chembl_db}' AS chembl (TYPE sqlite, READ_ONLY);
        CREATE TEMP TABLE targets AS
            SELECT 
                DISTINCT "${column}" AS target_chembl_id
            FROM read_csv(
                '${target_table}',
                delim = '\\t',
                header = true
            );
        USE chembl;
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
            JOIN main.targets AS targets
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

}


process ChemblMechanisms {

    tag "v${chembl_version}"
    stageInMode 'link'

    publishDir( 
        "${params.outputs}/compounds",
        mode: 'copy',
        saveAs: { "${it}" },
    )
    
    input:
    val chembl_url
    val chembl_version
    path chembl_db

    output:
    path "mechanisms.tsv.gz"

    script:
    if ( "${chembl_db}" == 'placeholder' ) {
        """
        set -euox pipefail
        SLEEP_TIME=0.3  # seconds between paged API requests

        fetch_json() (
            local url="\$1"
            local tries=8
            local delay=2
            for i in \$(seq 1 \$tries)
            do
                if curl -sS --fail-with-body \
                    ${user_agent()} \\
                    -H 'Accept: application/json' \
                    -D headers.txt \
                    -o response.json \
                    --connect-timeout 10 --max-time 120 \
                    "\$url"
                then
                    head -c1 response.json | grep -q '[\\{[]' && return 0
                fi
                echo "WARN: attempt \$i failed for \$url" >&2
                sleep "\$((delay ** i))"
            done
            echo "ERROR: giving up on \$url" >&2
            return 1
        )

        parse_json () (
            jq -r '
                .mechanisms[] | [
                    .target_chembl_id, 
                    .molecule_chembl_id,
                    .action_type,
                    .mechanism_of_action,
                    .max_phase
                ] | @tsv' \
            | sort -u
        )

        root_url="${chembl_url}/chembl/api/data/mechanism.json"
        header=(target_chembl_id molecule_chembl_id action_type mechanism_of_action max_phase)
        
        printf "\$(IFS=\$'\\t'; echo "\${header[*]}")\\n" \
        > mech.tsv

        query="direct_interaction=1&molecular_mechanism=1"
        init_url="\$root_url"'?limit=1000&'"\$query"
        
        fetch_json "\$init_url"
        jq -r '.page_meta.next' < response.json > next_page.txt
        parse_json < response.json >> mech.tsv

        np=\$(cat next_page.txt)
        while [ "\$np" != "null" ]
        do  
            sleep 0.3
            fetch_json "${chembl_url}\$np"
            parse_json < response.json >> mech.tsv
            jq -r '.page_meta.next' < response.json > next_page.txt
            np=\$(cat next_page.txt)
        done

        head -n1 mech.tsv | cat - <(tail -n+2 mech.tsv | sort -u) > mech-sorted.tsv \
        && mv mech-sorted.tsv mech.tsv
        gzip --best mech.tsv

        # == Phase 1: fetch all compound forms for each mechanism molecule
        parse_forms () (
            jq -r --arg mol_id "\$1" \
                '.molecule_forms[] | [\$mol_id, .molecule_chembl_id] | @tsv'
        )
        root_forms_url="${chembl_url}/chembl/api/data/molecule_form.json"

        printf "molecule_chembl_id\\tform_chembl_id\\n" > forms.tsv

        zcat mech.tsv.gz | tail -n+2 | cut -f2 | sort -u \
        | while read mol_id
        do
            sleep \$SLEEP_TIME
            fetch_json "\${root_forms_url}?molecule_chembl_id=\${mol_id}&limit=1000"
            parse_forms "\$mol_id" < response.json >> forms.tsv
            jq -r '.page_meta.next' < response.json > next_page.txt
            np=\$(cat next_page.txt)
            while [ "\$np" != "null" ]
            do
                sleep \$SLEEP_TIME
                fetch_json "${chembl_url}\${np}"
                parse_forms "\$mol_id" < response.json >> forms.tsv
                jq -r '.page_meta.next' < response.json > next_page.txt
                np=\$(cat next_page.txt)
            done
        done

        # == Phase 2: fetch molecule data for all unique form IDs
        parse_mol () (
            jq -r '.molecules[] | [
                .molecule_chembl_id,
                .pref_name,
                .molecule_structures.standard_inchi_key,
                .molecule_structures.canonical_smiles
            ] | @tsv'
        )
        root_mol_url="\${chembl_url}/chembl/api/data/molecule.json"

        printf "molecule_chembl_id\\tmolecule_name\\tmolecule_inchikey\\tmolecule_smiles\\n" > mol.tsv

        # batch the form IDs so the request URL stays short, however many there are
        tail -n+2 forms.tsv | cut -f2 | sort -u | split -l 50 - 'form_ids_'
        for form_file in form_ids_*
        do
            [ -e "\$form_file" ] || continue
            form_ids=\$(paste -s -d, "\$form_file")
            sleep \$SLEEP_TIME
            fetch_json "\${root_mol_url}?molecule_chembl_id__in=\${form_ids}&limit=1000"
            parse_mol < response.json >> mol.tsv
            jq -r '.page_meta.next' < response.json > next_page.txt
            np=\$(cat next_page.txt)
            while [ "\$np" != "null" ]
            do
                sleep \$SLEEP_TIME
                fetch_json "${chembl_url}\${np}"
                parse_mol < response.json >> mol.tsv
                jq -r '.page_meta.next' < response.json > next_page.txt
                np=\$(cat next_page.txt)
            done
        done
        
        python -c '
        import pandas as pd

        (
            pd.read_csv("mech.tsv.gz", sep="\\t")
            .merge(pd.read_csv("forms.tsv", sep="\\t"), on="molecule_chembl_id")
            .drop(columns=["molecule_chembl_id"])
            .rename(columns={"form_chembl_id": "molecule_chembl_id"})
            .merge(pd.read_csv("mol.tsv", sep="\\t"), on="molecule_chembl_id")
            .drop_duplicates()
            .to_csv("mechanisms.tsv.gz", sep="\\t", index=False)
        )
        '

        """
    }
    else {
        """
        set -euo pipefail

        echo "Using local ChEMBL SQLite DB: ${chembl_db}" >&2

        mkdir duckdb
        duckdb <<EOF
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
    set -euo pipefail

    mkdir duckdb
    duckdb <<EOF
    SET home_directory='duckdb';

    INSTALL sqlite;
    LOAD sqlite;

    COPY (
        WITH assay_summary AS (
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
                    AS interaction_assay_confidence_max

            FROM read_csv('${assays}', delim = '\\t')
            GROUP BY
                target_chembl_id,
                molecule_chembl_id
        ),

        mechanism_summary AS (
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
                molecule_chembl_id
        )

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

            m.interaction_mechanism_is_inhibitor,
            m.interaction_mechanism_action_type,
            m.interaction_mechanism_of_action

        FROM assay_summary AS a
        FULL OUTER JOIN mechanism_summary AS m
            ON 
                a.target_chembl_id = m.target_chembl_id
                AND a.molecule_chembl_id = m.molecule_chembl_id
    ) TO 'interactions.tsv' (HEADER, DELIMITER '\\t');
    EOF

    gzip --best interactions.tsv

    rm -r duckdb
    
    """

}



