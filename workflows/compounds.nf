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
    targets_ch
    chembl_version
    chembl_db
    
    main:
    ChemblAssayCmpds(
        targets_ch,
        Channel.value( "target_chembl_id" ),
        chembl_version,
        chembl_db,
        Channel.value( params.min_pchembl ),
    )
    ChemblMechanisms(
        chembl_version,
        chembl_db,
    )

    SummarizeInteractions(
        ChemblAssayCmpds.out,
        ChemblMechanisms.out,
        chembl_db,
        Channel.value( params.molecule_buckets ),
        Channel.value( params.target_buckets ),
    )

    emit:
    SummarizeInteractions.out

}


workflow CompoundInfo {

    take:
    interaction_ch
    chembl_version
    chembl_db
    unichem_db
    
    main:
    MoleculeInfo(
        interaction_ch,
        Channel.value( "molecule_chembl_id" ),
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
        Channel.value( params.molecule_buckets ),
    )

    emit:
    molecules = VendorCounts.out
    vendors = UniChemReferences.out

}
