process SummarizeOrthology {

    tag "${id}"
    label 'big_mem'

    publishDir( 
        "${params.outputs}/orthology", 
        mode: 'copy',
        saveAs: { "${id}.${it}" }
    )

    input:
    tuple val( id ), path( table )

    output:
    tuple val( id ), path( 'plots/alignment-metrics.{csv,png}' ), emit: plots

    script:
    """
    python ${projectDir}/bin/py/describe.py "${table}"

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
    python ${projectDir}/bin/py/get-coverage-cutoff.py \\
        "${full_table}" "${rbh_table}" "${cutoff_fallback}"

    """

}


process RankHits {

    // Annotates every DIAMOND hit with forward/reverse ranks, relative bit scores and best-hit
    // flags (see hit_ranks_py in snippets.nf). Nothing is filtered here: reciprocity is an
    // annotation, and all rankings are conditional on the alignments DIAMOND reported.

    tag "${id}"
    label 'med_mem'

    publishDir( 
        "${params.outputs}/diamond/ranked", 
        mode: 'copy',
        saveAs: { "${id}.${it}" }
    )

    input:
    tuple val( id ), path( hits ), path( targets )
    val max_hits

    output:
    tuple val( id ), path( "hits-ranked.tsv.gz" )

    script:
    """
    python ${projectDir}/bin/py/rank-hits.py \\
        "${hits}" "${targets}" "${max_hits}"
    
    """

}
