include { 
   UniProtFASTAFromTaxonID;
} from '../modules/uniprot.nf'
include {
   OrthologInfo as Orthologs;
} from '../modules/uniprot.nf'

workflow OrthologSeqs {

    take:
    sample_sheet_ch

    main:
    sample_sheet_ch
        .splitCsv( 
            header: true,
            sep: ',',
        )
        .map { v -> 
            tuple( v.organism_id.toString(), v.organism_id ) 
        }
        .unique()
        | UniProtFASTAFromTaxonID  // Organism ID, FASTAs gz

    emit:
    UniProtFASTAFromTaxonID.out

}

workflow OrthologInfo {

    take:
    orthology_table
    ortholog_seqs

    main:
    Orthologs(
        orthology_table
            .combine( 
                ortholog_seqs, 
                by: 0, 
            ),
        Channel.value( "ortholog_uniprot_id" ),
    )

    emit:
    Orthologs.out

}
