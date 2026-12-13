include { 
   ChemblTargetTaxonomy;
} from '../modules/chembl/taxonomy.nf'
include { 
   TaxonRanks;
} from '../modules/taxonkit.nf'
include { 
   MergeTables;
} from '../modules/utils.nf'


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
    chembl_version
    chembl_db
    taxonkit_db

    main:
    ChemblTargetTaxonomy(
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
    MergeTables(
        ChemblTargetTaxonomy.out
            .combine( TaxonRanks.out )
            .map { v -> ["target_taxonomy"] + v },
        Channel.value( [
            how: "left",
            key: ["target_taxon_id"],
            validate: "1:1",
            dir: "tables",
            filename: "target_taxonomy",
            sort: ["target_taxon_id"],
        ] ),
    )

    emit:
    MergeTables.out.map { v -> v[-1] }

}