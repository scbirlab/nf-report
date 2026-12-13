include { 
   FetchChemblTargets;
   FetchChemblProteins;
} from '../modules/chembl/targets.nf'
include { 
   BatchProteinAccessions;
   ResolveProteinAccessions;
   ProteinAccessionTable;
} from '../modules/chembl/target-proteins.nf'
include { 
   MergeTables;
} from '../modules/utils.nf'


workflow ProteinAccessions {

    take:
    proteins
    driver

    main:
    BatchProteinAccessions(
        proteins,
        Channel.value( params.batch_size ),
    )

    ResolveProteinAccessions(
        BatchProteinAccessions.out
            .flatMap { version, batches ->
                batches.collect { batch ->
                    tuple( version, batch )
                }
            },
        Channel.value(
            file(
                "${projectDir}/bin/sh/protein-accessions.sh",
                checkIfExists: true,
            )
        ),
    )

    ProteinAccessionTable(
        proteins.join(
            ResolveProteinAccessions.out.groupTuple(),
            by: 0,
        ),
        driver,
    )

    emit:
    proteins = ProteinAccessionTable.out.proteins
    summary = ProteinAccessionTable.out.summary

}


workflow TargetInfo {

   take:
   chembl_version
   chembl_db

   main:
   FetchChemblTargets(
      chembl_version,
      chembl_db,
      Channel.value( params.target_buckets ),
   )
   FetchChemblProteins(
      chembl_version,
      chembl_db,
      Channel.value( params.target_buckets ),
   )

   ProteinAccessions(
        FetchChemblProteins.out,
        Channel.value(
            file(
                "${projectDir}/bin/py/target-proteins.py",
                checkIfExists: true,
            )
        ),
   )

   MergeTables(
      FetchChemblProteins.out
         .combine( 
            ProteinAccessions.out.proteins, 
            by: 0,
      ),
      Channel.value( [
         how: "left",
         key: ["target_protein_uniprot_id"],
         validate: "m:1",
         dir: "tables",
         filename: "target_proteins",
         partition: ["target_bucket"],
         sort: [
            "target_chembl_id", 
            "target_protein_uniprot_id", 
            "target_protein_component_id",
        ],
      ] )
   )

   emit:
   targets = FetchChemblTargets.out
      .map { v -> v[-1] }
   proteins = MergeTables.out
      .map { v -> v[-1] }
}
