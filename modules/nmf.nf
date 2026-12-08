process factorise_nmf {

    tag "${id}"
    label 'big_mem'
    time '48h'

    publishDir( 
        "${params.outputs}/targets/nmf", 
        mode: 'copy',
        saveAs: { "${id}.${it}" }
    )

    input:
    tuple val( id ), path( matrix )

    output:
    tuple val( id ), path( '*.tsv.gz' ), emit: factors
    tuple val( id ), path( 'plots/*.{csv,png}' ), emit: plots

    script:
    """
    python "${projectDir}"/bin/py/do_nmf.py "${matrix}"
    """
}
