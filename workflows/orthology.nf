include {
   AFDBClusters;
} from '../modules/afdb.nf'
include {
   FindCoverageCutoff;
   AnnotateCoverage;
} from '../modules/coverage.nf'
include { 
   BuildDiamondDB;
   Diamond;
} from '../modules/diamond.nf'
include { 
   RankHits;
} from '../modules/orthology.nf'
include {
   BuildTargetProteinFASTA;
} from '../modules/chembl/target-proteins.nf'


workflow Orthology {

   take:
   targets
   proteins
   ortholog_seq

   main:
   BuildTargetProteinFASTA(
      proteins,
      Channel.value(
         file(
               "${projectDir}/bin/py/target-proteins.py",
               checkIfExists: true,
         )
      ),
      Channel.value(params.test),
   )

   ortholog_seq
      | BuildDiamondDB

   Diamond(
      BuildDiamondDB.out
         .combine( BuildTargetProteinFASTA.out.fasta ),
      Channel.value( params.diamond_evalue ),
      Channel.value( params.diamond_max_hits ),
   )

   // Annotate every hit with ranks and best-hit flags; nothing is filtered here
   if ( params.afdb_clusters != null ) {

      AFDBClusters(
         Channel.value( file(
               params.afdb_clusters, 
               checkIfExists: true,
         ) ),
         Diamond.out.data
            .map { v -> v[1] }
            .collect( sort: true ),
         proteins,
      )
      afdb_lookup = AFDBClusters.out.first()

   } else {

      afdb_lookup = Channel.value(
         file("${projectDir}/assets/placeholder", checkIfExists: true)
      )

   }

   RankHits(
      Diamond.out.data
         .combine( targets )
         .combine( proteins ),
      Channel.value( file(
         "${projectDir}/bin/py/rank-hits.py", 
         checkIfExists: true,
      ) ),
      Channel.value( params.diamond_max_hits ),
      afdb_lookup,
      Channel.value( params.afdb_clusters != null ),
   )

   FindCoverageCutoff(
      RankHits.out
         .map { v -> v[1] }
         .collect(sort: true),
      Channel.value( file(
            "${projectDir}/bin/py/coverage_cutoff.py",
            checkIfExists: true,
      ) ),
      Channel.value( file(
            "${projectDir}/bin/py/estimate-coverage.py",
            checkIfExists: true,
      ) ),
      Channel.value( params.coverage_cutoff_fallback ),
      Channel.value( params.coverage_fit_max_pairs ),
      Channel.value( params.plots ),
   )

   AnnotateCoverage(
      RankHits.out,
      FindCoverageCutoff.out.cutoff.first(),
   )

   emit:
   hits = AnnotateCoverage.out
   target_protein_search_manifest = BuildTargetProteinFASTA.out.manifest

}