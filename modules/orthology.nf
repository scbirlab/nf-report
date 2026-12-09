process SummarizeOrthology {

    label 'big_mem'

    publishDir( 
        "${params.outputs}/orthology", 
        mode: 'copy',
        saveAs: { "${it}" }
    )

    input:
    tuple path( orthology ), path( orthologs )

    output:
    path( 'plots/alignment-metrics.{csv,png}' ), emit: plots

    script:
    """
    python "${projectDir}"/bin/py/describe.py "${orthology}" "${orthologs}"

    """
}

process FindCoverageCutoff {

    tag "${id}"
    label 'big_mem'

    publishDir( 
        "${params.outputs}/orthology", 
        mode: 'copy',
        saveAs: { "${id}.${it}" }
    )

    input:
    tuple val( id ), path( full_table ), path( rbh_table )
    val cutoff_fallback

    output:
    tuple val( id ), path( 'coverage-cutoff.txt' ), emit: cutoff
    tuple val( id ), path( 'coverage-cutoff-method.csv' ), emit: cutoff_table
    tuple val( id ), path( 'plots/cov-cutoff*.{csv,png}' ), emit: plots
    tuple val( id ), path( 'plots/rbh-before-after-hist.{csv,pdf}' ), emit: histograms

    script:
    """
    python "${projectDir}"/bin/py/get-coverage-cutoff.py \\
        "${full_table}" "${rbh_table}" "${cutoff_fallback}"

    """

}


process RankHits {

    // Annotates every DIAMOND hit with forward/reverse ranks, 
    // relative bit scores and best-hit
    // Nothing is filtered here: reciprocity is an
    // annotation, and all rankings are conditional on the alignments 
    // DIAMOND reported.

    tag "${id}"
    label 'med_mem'

    publishDir( 
        "${params.outputs}/tables/orthology", 
        mode: 'copy',
        saveAs: { "ortholog_taxon_id=${id}/${it}" }
    )

    input:
    tuple val( id ), path( hits ), path( targets ), path( proteins )
    path script
    val max_hits
    path afdb_lookup
    val afdb_enabled

    output:
    tuple val( id ), path( "orthology.tsv.gz" )

    script:
    def afdb = afdb_enabled ? "\"${afdb_lookup}\"" : ""
    """
    python "${script}" \\
        "${hits}" "${targets}" "${proteins}" \\
        "${max_hits}" ${afdb}
    
    """

}
