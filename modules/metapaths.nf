process CompileMetapaths {

    tag "${specification}"

    publishDir(
        "${params.outputs}/metapaths/specification",
        mode: 'copy',
    )

    input:
    path specification
    path compiler
    val min_pchembl

    output:
    path "compiled/metapath-plan.json", emit: plan
    path "compiled/metapaths.yaml", emit: specification
    path "compiled/metapaths.tsv", emit: metapaths
    path "compiled/features.tsv", emit: features
    path "compiled/excluded-metapaths.tsv", emit: excluded

    script:
    """
    set -euox pipefail

    python "${compiler}" "${specification}" \\
        --min-pchembl "${min_pchembl}" \\
        --output-dir compiled

    """

}


process GenerateMetapathSQL {

    publishDir(
        "${params.outputs}/metapaths",
        mode: 'copy',
    )

    input:
    path plan
    path generator
    path relations
    path molecule_relations

    output:
    path "sql", emit: sql

    script:
    """
    set -euox pipefail

    python "${generator}" "${plan}" \\
        --relations "${relations}" \\
        --molecule-relations "${molecule_relations}" \\
        --output-dir sql

    """

}


process GenerateMetapathFeatures {

    tag "${id}"
    label 'big_mem'
    stageInMode 'link'

    publishDir(
        "${params.outputs}/metapaths/observed",
        mode: 'copy',
        saveAs: {
            "ortholog_taxon_id=${id}/${it.tokenize('/').last()}"
        },
    )

    input:
    tuple val( id ),
        path( orthology, stageAs: 'orthology.tsv.gz' )
    path sql
    path targets, stageAs: 'targets.tsv.gz'
    path components, stageAs: 'components.tsv.gz'
    path interactions, stageAs: 'interactions.tsv.gz'
    path essentiality, stageAs: 'annotation/*'
    path search_manifest,
        stageAs: 'target-protein-search-manifest.tsv.gz'
    val interactions_enabled
    val essentiality_enabled
    val diamond_max_hits

    output:
    tuple val( id ),
        path( "features/*.parquet" ),
        emit: features
    tuple val( id ),
        path( "features/partition.tsv" ),
        emit: metadata

    script:
    def essentiality_path = essentiality.toString()
        .replace("'", "''")

    def essentiality_load = essentiality_enabled ? """
    INSERT INTO essentiality

    SELECT
        ortholog_taxon_id::BIGINT,
        ortholog_uniprot_id,
        ortholog_is_essential::BOOLEAN

    FROM read_csv(
        '${essentiality_path}',
        delim = '\\t',
        header = true,
        all_varchar = true,
        nullstr = ['', 'NA']
    )

    WHERE
        ortholog_taxon_id::BIGINT
            = getvariable('taxon_id');

    """ : ""

    """
    set -euox pipefail

    mkdir -p features

    {

        cat <<'EOF'

    SET threads = ${task.cpus};

    SET preserve_insertion_order = false;

    SET VARIABLE taxon_id = ${id}::BIGINT;

    CREATE TEMP TABLE essentiality (

        ortholog_taxon_id BIGINT,

        ortholog_uniprot_id VARCHAR,

        ortholog_is_essential BOOLEAN,

        PRIMARY KEY (
            ortholog_taxon_id,
            ortholog_uniprot_id
        )

    );

    ${essentiality_load}

    .read sql/relations.sql

    EOF

        printf "SET VARIABLE plan_digest = '%s';\\n" \\
            "\$(cat sql/plan-digest.txt)"

        printf "SET VARIABLE sql_digest = '%s';\\n" \\
            "\$(cat sql/sql-digest.txt)"

        for source in target_protein target molecule
        do

            if [ "\$source" = "molecule" ]
            then

                if [ "${interactions_enabled}" != "true" ]
                then
                    continue
                fi

                printf '.read sql/molecule-relations.sql\\n'

            fi

            if [ -f "sql/\$source.sql" ]
            then

                printf '.read sql/%s.sql\\n' "\$source"

            fi

        done

        cat <<'EOF'

    COPY (

        SELECT

            getvariable('taxon_id')
                AS ortholog_taxon_id,

            getvariable('plan_digest')
                AS plan_digest,

            getvariable('sql_digest')
                AS sql_digest,

            TRUE
                AS search_task_succeeded,

            ${diamond_max_hits}::BIGINT
                AS diamond_max_hits,

            ${interactions_enabled}::BOOLEAN
                AS interactions_supplied,

            ${essentiality_enabled}::BOOLEAN
                AS essentiality_supplied,

            (
                SELECT COUNT(*)
                FROM essentiality
            ) AS n_essentiality_annotations,

            (
                SELECT COUNT(*)
                FROM essentiality
                WHERE ortholog_is_essential IS NOT NULL
            ) AS n_resolved_essentiality_annotations,

            COUNT(*)
                AS n_component_records,

            COUNT(*) FILTER (
                WHERE target_protein_in_search::BOOLEAN
            ) AS n_component_records_searched,

            COUNT(
                DISTINCT target_protein_search_id
            ) FILTER (
                WHERE target_protein_in_search::BOOLEAN
            ) AS n_search_sequences,

            'observed_lower_bounds'
                AS count_semantics,

            'not_interpretable_as_absence'
                AS missing_row_semantics

        FROM read_csv(
            'target-protein-search-manifest.tsv.gz',
            delim = '\\t',
            header = true,
            all_varchar = true
        )

    ) TO 'features/partition.tsv' (
        FORMAT CSV,
        HEADER,
        DELIMITER '\\t'
    );

    EOF

    } > execute.sql

    duckdb -bail metapaths.duckdb < execute.sql

    """

}


process GenerateSourceAttributes {

    label 'some_mem'

    publishDir(
        "${params.outputs}/metapaths/source_attributes",
        mode: 'copy',
    )

    input:
    path targets
    path components
    path interactions
    path driver
    val interactions_enabled

    output:
    path "*_attributes.tsv.gz"

    script:

    def interactions_arg = interactions_enabled
        ? "--interactions \\"${interactions}\\""
        : ""

    """
    set -euox pipefail

    export POLARS_MAX_THREADS=${task.cpus}

    python "${driver}" \\
        --targets "${targets}" \\
        --components "${components}" \\
        ${interactions_arg}

    """

}