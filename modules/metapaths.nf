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
    path setup
    path partition
    val interactions_enabled
    val molecule_buckets

    output:
    path "sql", emit: sql

    script:

    def interaction_arg = interactions_enabled
        ? "--interactions"
        : ""

    """
    set -euox pipefail

    python "${generator}" "${plan}" \\
        --relations "${relations}" \\
        --molecule-relations "${molecule_relations}" \\
        --setup "${setup}" \\
        --partition "${partition}" \\
        --molecule-buckets ${molecule_buckets} \\
        ${interaction_arg} \\
        --output-dir sql

    """

}


process GenerateMetapathFeatures {

    tag "${id}"
    label 'big_mem'

    publishDir(
        "${params.outputs}/metapaths/observed",
        mode: 'copy',
        saveAs: {
            "ortholog_taxon_id=${id}/${it.tokenize('/').last()}"
        },
    )

    input:
    tuple val( id ),
        path( orthology, stageAs: 'orthology.parquet' )
    path sql
    path targets, stageAs: 'targets'
    path components, stageAs: 'components'
    path interactions, stageAs: 'interactions'
    path molecules, stageAs: 'molecules'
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
    def memory_mb = (task.memory.toMega() * 0.8) as long
    """
    set -euox pipefail

    mkdir -p features duckdb-spill

    duckdb -bail metapaths.duckdb <<'EOF'

    SET threads = ${task.cpus};
    SET memory_limit = '${memory_mb}MiB';
    SET temp_directory = 'duckdb-spill';
    SET preserve_insertion_order = false;

    SET VARIABLE taxon_id = ${id}::BIGINT;
    SET VARIABLE diamond_max_hits = ${diamond_max_hits};
    SET VARIABLE interactions_enabled = ${interactions_enabled};
    SET VARIABLE essentiality_enabled = ${essentiality_enabled};

    .read '${sql}/run.sql'

    EOF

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
        ? "--interactions \"${interactions}\""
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
