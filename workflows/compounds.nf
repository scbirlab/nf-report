include {
   MoleculeInfo;
} from '../modules/chembl/molecules.nf'
include { 
    ChemblAssayCmpds;
    ChemblMechanisms;
    SummarizeInteractions;
} from '../modules/chembl/interactions.nf'
include {
   UniChemReferences;
   VendorCounts;
} from '../modules/unichem.nf'

include {
    MergeTables;
} from '../modules/utils.nf'


workflow InteractionInfo {

    take:
    proteins_ch
    orthology_ch
    chembl_url
    chembl_version
    chembl_db
    
    main:
    MergeTables(
        proteins_ch
            .combine( 
                orthology_ch
                    .map { v -> v[-1] }
                    .collect(),
            )
            .map { v -> ["all"] + v},
        Channel.value( [
            how: "inner",
            key: ["target_protein_uniprot_id"],
            retain: ["target_chembl_id", "target_protein_uniprot_id"],
            validate: "m:m",
        ] )
    )
    ChemblAssayCmpds(
        MergeTables.out.map { v -> v[-1] },
        Channel.value( "target_chembl_id" ),
        chembl_url,
        chembl_version,
        chembl_db,
        Channel.value( params.min_pchembl ),
    )
    ChemblMechanisms(
        chembl_url,
        chembl_version,
        chembl_db,
    )

    SummarizeInteractions(
        ChemblAssayCmpds.out,
        ChemblMechanisms.out,
    )

    emit:
    SummarizeInteractions.out

}


workflow CompoundInfo {

    take:
    interaction_ch
    chembl_url
    chembl_version
    chembl_db
    unichem_db
    
    main:
    MoleculeInfo(
        interaction_ch,
        Channel.value( "molecule_chembl_id" ),
        chembl_url,
        chembl_version,
        chembl_db,
    )
    UniChemReferences(
        MoleculeInfo.out,
        unichem_db,
    )
    VendorCounts(
        MoleculeInfo.out,
        UniChemReferences.out,
    )

    emit:
    molecules = VendorCounts.out
    vendors = UniChemReferences.out

}
