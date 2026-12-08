process Gnomad {

    tag "v${version}"

    publishDir( 
        "${params.outputs}/gnomad", 
        mode: 'copy',
        saveAs: { "${it}" }
    )

    input:
    val version

    output:
    path "*.constraint_metrics.tsv", emit: table
    path "*.log.tsv", emit: log

    script:
    """
    curl -fL --retry 3 \\
        https://storage.googleapis.com/gcp-public-data--gnomad/release/${version}/constraint/gnomad.v${version}.constraint_metrics.tsv.bgz \\
        -o gnomad.v${version}.constraint_metrics.tsv.gz

    curl -fL --retry 3 \\
        https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/idmapping/by_organism/HUMAN_9606_idmapping.dat.gz \\
        -o uniprot-human-idmapping.tsv.gz

    {
        printf 'target_protein_uniprot_id\\ttarget_gene_ncbi_id\\n'
        zcat uniprot-human-idmapping.tsv.gz \\
        | awk -F '\\t' -v OFS='\\t' \\
            '\$2 == "GeneID" { print \$1, \$3 }'
    } \\
    > uniprot-to-gene.tsv

    python -c '
    import numpy as np
    import pandas as pd

    protein_key = "target_protein_uniprot_id"
    gene_key = "target_gene_ncbi_id"
    transcript = "protein_coding"

    mapping_df = (
        pd.read_csv(
            "uniprot-to-gene.tsv",
            sep="\\t",
            dtype="string",
        )
        .drop_duplicates()
        .groupby(protein_key)
        .agg(**{
            f"{gene_key}_count": (gene_key, "nunique"),
            gene_key: (gene_key, "first"),
        })
        .assign(
            target_gene_ncbi_id=lambda x: np.where(
                x[f"{gene_key}_count"] == 1,
                x[gene_key],
                None
            )
        )
        .reset_index()
    )
    mapping_df.to_csv(
        "uniprot-to-gene-map-agg.tsv", 
        sep="\\t", 
        index=False,
    )

    transcript_prefix = "NM_"
    renamer = {
        #"taxon_id": "target_taxon_id",
        "gene_id": gene_key,
        "transcript": "gnomad_transcript",
        "gene": "gnomad_gene_symbol",
        "canonical": "gnomad_canonical",
        "mane_select": "gnomad_mane_select",
        "lof.pLI": "gnomad_gene_pLI",
        "lof.oe_ci.upper": "gnomad_gene_LOEUF",
        "lof.oe": "gnomad_gene_lof_oe",
        "lof.exp": "gnomad_gene_lof_exp",
        "mis.oe": "gnomad_gene_missense_oe",
        "mis.z_score": "gnomad_gene_missense_z",
        "syn.z_score": "gnomad_gene_syn_z",
        "constraint_flags": "gnomad_constraint_flags",
    }
    gnomad_df = (
        pd.read_csv(
            "gnomad.v${version}.constraint_metrics.tsv.gz", 
            sep="\\t",
            usecols=list(renamer),
            dtype={
                "gene_id": "string",
                "gene": "string",
                "transcript": "string",
            },
        )
        .query("gene.str.len() > 0")
        .query("transcript.str.startswith(@transcript_prefix)")
        .query("mane_select")
        .assign(taxon_id=9606)
        .rename(columns={"taxon_id": "target_taxon_id"})
        .rename(columns=renamer)
    )
    annotated_df = (
        mapping_df
        .dropna() 
        .merge(
            gnomad_df,
            on=[gene_key],
            how="left",
            validate="many_to_one",
        )
        .sort_values([
            protein_key,
            gene_key,
        ])
    )

    annotated_df.to_csv(
        "gnomad.v${version}.constraint_metrics.tsv", 
        sep="\\t", 
        index=False,
    )

    if annotated_df.shape[0] == 0:
        raise ValueError("Annotation produced 0 rows!")

    matched = annotated_df["gnomad_transcript"].notna()

    if matched.sum() == 0:
        raise ValueError("No UniProt-gnomAD matches!")

    log_df = pd.DataFrame([{
        "n_proteins": annotated_df[protein_key].nunique(),
        "n_proteins_mapped_to_gene": (
            annotated_df[gene_key].notna().sum()
        ),
        "n_proteins_ambiguous_gene": (
            annotated_df["target_gene_ncbi_id_count"] > 1
        ).sum(),
        "n_gnomad_genes": (
            gnomad_df[gene_key].nunique()
        ),
        "n_gnomad_genes_mapped_to_uniprot": (
            annotated_df.loc[matched, gene_key].nunique()
        ),
        "n_proteins_mapped_to_gnomad": matched.sum(),
        "n_proteins_with_LOEUF": (
            annotated_df["gnomad_gene_LOEUF"].notna().sum()
        ),
        "n_proteins_with_pLI": (
            annotated_df["gnomad_gene_pLI"].notna().sum()
        ),
        "n_proteins_with_missense_z": (
            annotated_df["gnomad_gene_missense_z"].notna().sum()
        ),
    }])

    log_df.to_csv(
        "gnomad.v${version}.log.tsv",
        sep="\\t",
        index=False,
    )

    print(log_df.T.to_string(header=False))
    '

    rm uniprot-to-gene.tsv uniprot-human-idmapping.tsv.gz

    """

}