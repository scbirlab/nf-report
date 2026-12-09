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
   UniProtFASTAFromTaxonID;
   fetch_fastas_from_uniprot_ids;
} from '../modules/uniprot.nf'


workflow Orthology {

   take:
   targets
   proteins
   ortholog_seq

   main:
   proteins
      .splitCsv( 
         header: true,
         sep: '\t',
      )
      // targets without a UniProt accession stay in the ChEMBL table but cannot be queried for sequences
      .filter { v -> 
         v.target_protein_uniprot_id 
         && v.target_protein_uniprot_id != 'NA' }
      .map { v -> 
         tuple( v.target_protein_uniprot_id, v.target_chembl_id ) 
      }
      .unique()
      .set { id_to_uniprot_to_chembl }

   ( params.test ? id_to_uniprot_to_chembl.take(100) : id_to_uniprot_to_chembl )
      .map { it[0] }
      .unique()
      .toSortedList()
      .flatten()
      .buffer( 
         size: Math.min( params.batch_size, 100 ), 
         remainder: true,
      )
      | fetch_fastas_from_uniprot_ids

   fetch_fastas_from_uniprot_ids.out.fasta
         .collectFile( 
            name: "chembl-targets.fasta.gz", 
            storeDir: "${params.outputs}/targets/sequences",
         )
         .set { uniprot_fastas }

   ortholog_seq
      | BuildDiamondDB

   Diamond(
      BuildDiamondDB.out
         .combine( uniprot_fastas ),
      Channel.value( params.diamond_evalue ),
      Channel.value( params.diamond_max_hits ),
   )

   // Annotate every hit with ranks and best-hit flags; nothing is filtered here
   if ( params.afdb_clusters != null ) {

      AFDBClusters(
         Channel.value(
            file(
               params.afdb_clusters, 
               checkIfExists: true,
            )
         ),
         Diamond.out.data
            .map { v -> v[1] }
            .collect( sort: true ),
      )
      afdb_lookup = AFDBClusters.out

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
      FindCoverageCutoff.out.cutoff,
   )

   emit:
   hits = AnnotateCoverage.out

}