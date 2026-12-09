include { 
   FetchChemblTargets;
   FetchChemblProteins;
} from '../modules/chembl/targets.nf'

workflow TargetInfo {

   take:
   chembl_version
   chembl_db

   main:
   FetchChemblTargets(
      chembl_version,
      chembl_db,
   )
   FetchChemblProteins(
      chembl_version,
      chembl_db,
   )

   emit:
   targets = FetchChemblTargets.out
      .map { v -> v[-1] }
   proteins = FetchChemblProteins.out
      .map { v -> v[-1] }
}
