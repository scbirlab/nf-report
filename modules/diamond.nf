process BuildDiamondDB {

    // a failed database build would silently drop a species from the comparison, so stop instead
    errorStrategy 'terminate'
    stageInMode 'link'
    time '1h'

    tag "${id}"

    input:
    tuple val( id ), path( fasta )

    output:
    tuple val( id ), path( "db.dmnd" )

    script:
    """
    if [ -s "${fasta}" ]
    then
        diamond makedb --in "${fasta}" -d db.dmnd
    else
        echo "${fasta} is empty!"
        exit 1
    fi
    """

}


process Diamond {

    tag "${id}"

    publishDir( 
        "${params.outputs}/diamond/hits", 
        mode: 'copy',
        saveAs: { "${id}.${it}" }
    )

    input:
    tuple val( id ), path( db ), path( queries )
    val evalue
    val max_hits

    output:
    tuple val( id ), path( "hits.tsv.gz" ), emit: data
    tuple val( id ), path( "hit_count.tsv.gz" ), emit: stats

    script:
    """
    set -euox pipefail

    # Coverage is measured from alignment coordinates (aligned span / sequence length), not from
    # the gapped alignment length. DIAMOND reports only the best HSP per (query, subject) pair by
    # default, so the span is that of the best local alignment (multi-domain similarity is
    # under-counted). --max-hsps is deliberately left unset: the DIAMOND docs say a non-default
    # value forces a full-matrix Smith-Waterman recomputation.
    # --max-target-seqs 0 reports every alignment under the e-value threshold. Note that DIAMOND
    # also uses this value in its search heuristics, so a non-zero cap can change which hits are found.
    # raw_score is reported next to bit_score because bit scores are rounded, which creates artificial ties.
    
    header="target_protein_uniprot_id,ortholog_uniprot_id,target_protein_accession,ortholog_accession,target_protein_length,ortholog_length,orthology_alignment_length,orthology_identity,orthology_gap_openings,orthology_mismatches,orthology_e_value,orthology_bit_score,orthology_aln_target_start,orthology_aln_target_end,orthology_aln_ortholog_start,orthology_aln_ortholog_end,orthology_raw_score,orthology_target_coverage,orthology_ortholog_coverage"
    
    diamond blastp \\
        --query "${queries}" \\
        --db "${db}" \\
        --ultra-sensitive \\
        --evalue ${evalue} \\
        --outfmt 6 \\
            qseqid sseqid qlen slen length \\
            pident gapopen mismatch evalue bitscore \\
            qstart qend sstart send score \\
        --max-target-seqs ${max_hits} \\
        --threads ${task.cpus} \\
    | awk -v OFS='\\t' -v header="\${header//,/\$'\\t'}" '
        BEGIN { print header } 
        { 
            split(\$1, target_id, "|"); 
            split(\$2, ortho_id, "|");
            \$6=(\$6/100);
            print target_id[2], ortho_id[2], \$0, (\$12-\$11+1)/\$3, (\$14-\$13+1)/\$4
        }
    ' \\
    > hits.tsv

    # rough histogram
    awk -F'\\t' -v OFS='\\t' \\
        '
            BEGIN { print "ortholog_uniprot_id", "ortholog_count" }
            (NR == 1) { for ( i=0; i<=NF; i++ ) a[\$i]=i }
            (NR > 1) { c[\$a["ortholog_uniprot_id"]]++ }
            END { for ( p in c ) print p, c[p] }
        ' \\
        hits.tsv \\
    > hit_count.tsv
    
    gzip --best hits.tsv
    gzip --best hit_count.tsv

    """

}
