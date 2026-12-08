
include { 
   ChemblTargetTaxonomy;
} from '../modules/chembl/taxonomy.nf'
include { 
   TaxonRanks;
   TaxonRanks as ChemblTaxon;
} from '../modules/taxonkit.nf'

workflow OrthologTaxonomy {

    take:
    sample_sheet_ch
    taxonkit_db

    main:
    TaxonRanks(
      sample_sheet_ch
         .combine( taxonkit_db ),
      Channel.value( [
         col: "organism_id",
         dir: "organism",
         sep: ",",
      ] ),
   )

   emit:
   TaxonRanks.out

}

workflow TargetTaxonomy {

    take:
    chembl_url
    chembl_version
    chembl_db
    taxonkit_db

    main:
    ChemblTargetTaxonomy(
        chembl_url,
        chembl_version,
        chembl_db,
    )
    TaxonRanks(
        ChemblTargetTaxonomy.out
            .combine( taxonkit_db ),
        Channel.value( [
            col: "target_taxon_id",
            dir: "chembl",
            sep: "\$'\\t'",
        ] ),
    )

    emit:
    TaxonRanks.out

}