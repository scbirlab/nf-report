process BatchProteinAccessions {

    tag "v${chembl_version}"

    input:
    tuple val( chembl_version ), path( proteins )
    val batch_size

    output:
    tuple val( chembl_version ), path('accessions-*.txt', arity: '1..*')

    script:
    """
    #!/usr/bin/env python
    from itertools import batched
    from pathlib import Path

    import polars as pl

    accessions = (
        pl.scan_parquet(
            "${proteins}/**/*.parquet", 
            hive_partitioning=True,
        )
        .select("target_protein_uniprot_id")
        .drop_nulls()
        .unique()
        .sort("target_protein_uniprot_id")
        .collect()
        .to_series()
        .to_list()
    )
    batch_size = ${batch_size}
    for i, acc_batch in enumerate(batched(accessions, batch_size)):
        Path(f"accessions-{i:04d}.txt").write_text(
            "".join(
                f"{acc}\\n"
                for acc in acc_batch
            )
        )

    """
}


process ResolveProteinAccessions {

    tag "v${chembl_version}:${batch}"

    input:
    tuple val( chembl_version ), path( batch )
    path resolver

    output:
    tuple val( chembl_version ), path( 'accession-map.tsv' )

    script:
    """
    set -euox pipefail

    bash "${resolver}" "${batch}"

    """
}


process ProteinAccessionTable {

    tag "v${chembl_version}"
    label 'some_mem'

    publishDir(
        "${params.outputs}/targets/provenance",
        mode: 'copy',
        saveAs: { "${chembl_version}.${it}" },
    )

    input:
    tuple val( chembl_version ), path( proteins ), path( mappings, stageAs: 'maps-????/*' )
    path script

    output:
    tuple val( chembl_version ), path('protein-accessions.parquet'), emit: proteins
    tuple val( chembl_version ), path( 'accession-resolution-summary.tsv' ), emit: summary

    script:
    """
    set -euox pipefail

    python "${script}" accession-table \
        "${proteins}" maps-*/*.tsv

    """
}


process BuildTargetProteinFASTA {

    label 'some_mem'

    publishDir(
        "${params.outputs}/targets/sequences",
        mode: 'copy',
        pattern: '*.gz',
    )

    publishDir(
        "${params.outputs}/targets/provenance",
        mode: 'copy',
        pattern: 'sequence-validation-summary.json',
    )

    input:
    path proteins
    path driver
    val test

    output:
    path 'chembl-target-proteins.fasta.gz', emit: fasta
    path 'target-protein-search-manifest.tsv.gz', emit: manifest
    path 'sequence-validation-summary.json', emit: summary

    script:
    def test_arg = test ? '--test' : ''
    """
    set -euox pipefail

    python "${driver}" fasta-input "${proteins}" ${test_arg}

    bioino table2fasta \
        --name name \
        --sequence sequence \
        < fasta-input.tsv \
    | gzip --best \
        > chembl-target-proteins.fasta.gz

    gzip --best target-protein-search-manifest.tsv
    rm fasta-input.tsv

    """
}
