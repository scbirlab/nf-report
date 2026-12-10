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
        --tier "${tier}" \\
        --min-pchembl "${min_pchembl}" \\
        --output-dir compiled

    """

}


process GenerateMetapathFeatures {

    tag "${id}"
    label 'big_mem'

    publishDir(
        "${params.outputs}/metapaths/observed",
        mode: 'copy',
        saveAs: { "ortholog_taxon_id=${id}/${it}" },
    )

    input:
    tuple val( id ), path( orthology )
    path plan
    path targets
    path components
    path interactions
    path essentiality

    path driver
    path feature_library
    path relation_library

    val interactions_enabled
    val essentiality_enabled

    output:
    tuple val( id ), path( "features/*.parquet" ), emit: features
    tuple val( id ), path( "features/partition.json" ), emit: metadata

    script:

    def interactions_arg = interactions_enabled
        ? "--interactions \"${interactions}\""
        : ""

    def essentiality_arg = essentiality_enabled
        ? "--essentiality \"${essentiality}\""
        : ""

    """
    set -euox pipefail

    export POLARS_MAX_THREADS=${task.cpus}

    python "${driver}" \\
        --taxon "${id}" \\
        --plan "${plan}" \\
        --targets "${targets}" \\
        --components "${components}" \\
        --orthology "${orthology}" \\
        ${interactions_arg} \\
        ${essentiality_arg} \\
        --output-dir features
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
