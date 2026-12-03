#!/usr/bin/env nextflow

/*
========================================================================================
   Pipeline to identify orthologs that have purchasable inhibitors
========================================================================================
   Github   : https://github.com/scbirlab/nf-report
   Contact  : Eachan Johnson <eachan.johnson@crick.ac.uk>
----------------------------------------------------------------------------------------
*/

nextflow.enable.dsl=2

pipeline_title = """\
   R E P O R T   P I P E L I N E
   =========================================================================
   Nextflow pipeline to identify orthologs that have purchasable inhibitors.
   
   """
   .stripIndent()

/*
========================================================================================
   Help text
========================================================================================
*/
if ( params.help ) {
   println pipeline_title + """\
         Command-line usage:
            nextflow run scbirlab/nf-report --organism_id <taxon ID>
         Config/sample sheet usage:
            nextflow run scbirlab/nf-report -c <config-file>

         The parameters can be provided either in the `nextflow.config` file or on the `nextflow run` command.
   
   """
   .stripIndent()
   exit 0
}

/*
========================================================================================
   Check parameters
========================================================================================
*/
if ( !params.sample_sheet ) {
   if ( !params.organism_id ) {
      throw new Exception("!!! PARAMETER MISSING: Please provide a sample sheet or at least --organism_id.")
   }
}

log.info pipeline_title + """\
   test mode               : ${params.test}
   inputs
      sample sheet         : ${params.sample_sheet}
      Taxon ID             : ${params.organism_id}
      Chembl URL           : ${params.chembl_url}
      TaxonKit DB          : ${params.taxonkit_db_url}
      gNOMAD version       : ${params.gnomad_version}
   parameters
      min. pChEMBL         : ${params.min_pchembl}
      min. LOEUF           : ${params.min_loeuf}
      min. ID              : ${params.min_identity}
      min. coverage        : ${params.min_coverage}
      DIAMOND e-value      : ${params.diamond_evalue}
      DIAMOND max. hits    : ${params.diamond_max_hits} (0 = uncapped)
      batch size           : ${params.batch_size}
      fetch inhibitors?    : ${params.inhibitors}
   output                  : ${params.outputs}
      make plots?          : ${params.plots}
   """
   .stripIndent()


/*
========================================================================================
   MAIN Workflow
========================================================================================
*/

// load modules
include { 
   ChemblStatus;
   fetch_chembl_compound_mechanisms;
   fetch_chembl_inhibitors;
   FetchChemblTargets;
   fetch_pubchem_id;
   fetch_target_taxonomy;
   fetch_vendors;
} from './modules/chembl.nf'
include { 
   fetch_chembl_tox;
} from './modules/chembl-tox.nf'
include { 
   BuildDiamondDB;
   Diamond;
} from './modules/diamond.nf'
include { 
   fetch_gnomad_constraints;
} from './modules/gnomad.nf'
include { 
   factorise_nmf;
} from './modules/nmf.nf'
include { 
   RankHits;
   SummarizeOrthology;
   FindCoverageCutoff;
} from './modules/orthology.nf'
include { 
   describe_provenance;
} from './modules/provenance.nf'
include { 
   silhouette;
   silhouette_nmf;
} from './modules/silhouette.nf'
include { 
   fetch_taxonkit_db;
   fetch_taxonomic_ranks;
} from './modules/taxonkit.nf'
include { 
   umaps_of_rbh_matrix;
   umaps_of_rbh_nmf;
} from './modules/umap.nf'
include { 
   fetch_fastas_from_organism_id;
   fetch_fastas_from_uniprot_ids;
   fetch_species_gene_names;
} from './modules/uniprot.nf'
include { 
   stack_tables;
   stack_tables as stack_tables2;
   stack_tables as stack_tables3;
   stack_tables as stack_tables4;
   filter_target_list;
   make_rbh_matrix;
   merge_tox_gnomad;
   merge_tables;
   merge_tables as merge_tables2;
   merge_tables as merge_tables3;
   merge_tables as merge_tables4;
} from './modules/utils.nf'



workflow {

   if ( !params.chembl_db ) {
      ChemblStatus(
         Channel.of( workflow.start )
      )
      ChemblStatus.out.version
         .first()
         .set { chembl_version }
   } else {
      Channel.value( file( params.chembl_db ).simpleName )
         .set { chembl_version }
   }

   Channel.value( 
      params.chembl_db 
      ? file( params.chembl_db, checkIfExists: true ) 
      : file( "${projectDir}/assets/placeholder" )  // must exist: some processes stage it with stageInMode 'link'
   )
      .set { chembl_db }

   Channel.value( params.chembl_url )
      .set { chembl_url }

   if ( params.sample_sheet ) {

      Channel.fromPath( 
         params.sample_sheet,
         checkIfExists: true, 
      )
         .set { sample_sheet_ch }

   }

   else {

      // One element, so header and row cannot be re-ordered by collectFile
      Channel.of( "organism_id\n${params.organism_id}\n" )
         .collectFile( 
            name: "sample-sheet.csv", 
            storeDir: "${params.outputs}/sample-sheet",
         )
         .set { sample_sheet_ch }

   }

   sample_sheet_ch
      .splitCsv( header: true )
      .set { sample_rows }

   fetch_taxonkit_db(
      Channel.of( params.taxonkit_db_url ),
   )

   fetch_taxonomic_ranks(
      sample_sheet_ch.combine( fetch_taxonkit_db.out ),
      Channel.value( "organism_id" ),
   )

   fetch_target_taxonomy(
      chembl_url,
      chembl_version,
      chembl_db,
   )
   FetchChemblTargets(
      chembl_url,
      chembl_version,
      chembl_db,
   )
   ChemblTargets = FetchChemblTargets.out
      .map { v -> v[-1] }
   fetch_gnomad_constraints(
      Channel.of( params.gnomad_version ),
   )

   if ( !params.test && params.fetch_tox ) {

      fetch_chembl_tox(
         chembl_url,
         Channel.value( params.tox_cell_lines ),
         chembl_version,
         chembl_db,
      )

      merge_tox_gnomad(
         ChemblTargets,
         fetch_chembl_tox.out.main,
         fetch_gnomad_constraints.out,
         Channel.value( "inner" ),
      )
      
   }

   ChemblTargets
      .splitCsv( 
         header: true, 
         elem: 0,
         sep: '\t',
      )
      // targets without a UniProt accession stay in the ChEMBL table but cannot be queried for sequences
      .filter { v -> v.target_uniprot_id && v.target_uniprot_id != 'NA' }
      .map { v -> tuple( v.target_uniprot_id, v.target_chembl_id ) }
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
         name: "canonical-targets.fasta.gz", 
         storeDir: "${params.outputs}/target-sequences",
      )
      .set { uniprot_fastas }

   sample_rows
      .map { v -> tuple( v.organism_id.toString(), v.organism_id ) }
      .unique()
      | fetch_fastas_from_organism_id  // Organism ID, FASTAs gz
      | BuildDiamondDB

   Diamond(
      BuildDiamondDB.out
         .combine( uniprot_fastas ),
      Channel.value( params.diamond_evalue ),
      Channel.value( params.diamond_max_hits ),
   )

   // Annotate every hit with ranks and best-hit flags; nothing is filtered here
   RankHits(
      Diamond.out.data
      .combine( ChemblTargets ),
      Channel.value( params.diamond_max_hits ),
   )

   merge_tables(
      RankHits.out
         .combine( ChemblTargets ),
      Channel.value( "inner" ),
      Channel.value( false ),
      Channel.value( false ),
   )

   merge_tables2(
      merge_tables.out
         .combine( fetch_gnomad_constraints.out ),
      Channel.value( "left" ),
      Channel.value( "targets/tables" ),
      Channel.value( "target_list.tsv" ),
   )
      | set { target_lists }
   
   fetch_species_gene_names(
      target_lists
         .combine( fetch_target_taxonomy.out ),
      Channel.value( "ortholog_uniprot_id" ),
   )
   stack_tables4(
      fetch_species_gene_names.out
         .map { tuple( "_all", it[1] ) }
         .groupTuple( by: 0 ),
      Channel.value( "targets" ),
      Channel.value( "tsv" ),
   ) 
      | SummarizeOrthology

   stack_tables4.out
      .combine( fetch_taxonomic_ranks.out )
      | make_rbh_matrix

   make_rbh_matrix.out.matrix
      | factorise_nmf

   factorise_nmf.out.factors
      .combine(make_rbh_matrix.out.row_data, by: 0)
      .combine(make_rbh_matrix.out.col_data, by: 0)
      | (
         umaps_of_rbh_nmf
         & silhouette_nmf
      )

   make_rbh_matrix.out.matrix
      .combine(make_rbh_matrix.out.row_data, by: 0)
      .combine(make_rbh_matrix.out.col_data, by: 0)
      | (
         umaps_of_rbh_matrix 
         & silhouette
      )

   FindCoverageCutoff(
      stack_tables4.out
         .combine( make_rbh_matrix.out.table, by: 0 ),
      Channel.value( params.coverage_cutoff_fallback ),
   )

   stack_tables4.out
      .combine( FindCoverageCutoff.out.cutoff, by: 0 )
      .combine( fetch_taxonomic_ranks.out )
      | describe_provenance

   if ( params.inhibitors ) {

      fetch_species_gene_names.out
         .combine( FindCoverageCutoff.out.cutoff.map { v -> v[1] } )
         .set { all_targets }
      filter_target_list(
         all_targets,
         Channel.value( params.min_loeuf ),
         Channel.value( params.min_identity ),
      )   

      filter_target_list.out
         .splitCsv( header: true, sep: '\t', elem: 1 )
         .map { v -> tuple( v[1].target_accession.split("\\|")[1], v[0] ) }  // uniprot_id, ID
         .unique()
         .combine( id_to_uniprot_to_chembl, by: 0 )  // uniprot_id, ID, chembl_id
         .map { v -> tuple( v[1], v[-1] ) }  // ID, chembl_id
         .unique()
         .map { v -> v[-1] }
         .unique()
         .set { chembl_targets_conserved }

      ( params.test ? chembl_targets_conserved.take(3) : chembl_targets_conserved )
         .toSortedList()
         .flatten()
         .buffer( 
            size: params.batch_size, 
            remainder: true,
         )
         .set { query_targets }

      fetch_chembl_inhibitors(
         query_targets,
         chembl_url,
         chembl_version,
         chembl_db,
         Channel.value( params.min_pchembl ),
      )

      fetch_chembl_compound_mechanisms(
         chembl_url,
         chembl_version,
         chembl_db,
      )

      stack_tables(
         fetch_chembl_inhibitors.out
            .map { v -> tuple( "all", v[-1] ) }
            .groupTuple( by: 0 ),
         Channel.value( false ),
         Channel.value( false ),
      )
      stack_tables.out
         .map { v -> v[-1] }
         .tap { inhibitor_table }
         .splitCsv( 
            header: true, 
            sep: '\t', 
            elem: 1, 
            by: 1,
         )
         .set { inhibitors }

      ( params.test ? inhibitors.take(3) : inhibitors )
         .map { v -> tuple( v.target_chembl_id, v.molecule_chembl_id ) }
         .set { inhibitors_by_target }

      fetch_pubchem_id(
         inhibitors_by_target
            .map { v -> v[-1] }
            .toSortedList()
            .flatten()
            .buffer( 
               size: Math.min( params.batch_size, ( params.test ? 10 : 1000 ) ), 
               remainder: true,
            ),
         chembl_url,
         chembl_version,
         chembl_db,
      )
         | fetch_vendors

      stack_tables2(
         fetch_vendors.out
            .map { v -> tuple( "all", v[1] ) }
            .unique()
            .groupTuple( by: 0 ) , // mol chembl id, target chembl id
         Channel.value( false ),
         Channel.value( false ),
      )

      stack_tables2.out
         .combine( inhibitor_table )
         .set { inhib_to_target }

      merge_tables3(
         inhib_to_target,
         Channel.value( "inner" ),
         Channel.value( false ),
         Channel.value( false ),
      )
      merge_tables4(
         fetch_species_gene_names.out
            .combine(
               merge_tables3.out,
               by: 0,
            ),
         Channel.value( "inner" ),
         Channel.value( "inhibitors-with-targets" ),
         Channel.value( "tsv" ),
      )

      stack_tables3(
         merge_tables3.out
            .groupTuple( by: 0 ),
         Channel.value( "inhibitors" ),
         Channel.value( "tsv" ),
      )

   }
   

}

/*
========================================================================================
   Workflow Event Handler
========================================================================================
*/

workflow.onComplete {

   println ( workflow.success ? """
      Pipeline execution summary
      ---------------------------
      Completed at: ${workflow.complete}
      Duration    : ${workflow.duration}
      Success     : ${workflow.success}
      workDir     : ${workflow.workDir}
      exit status : ${workflow.exitStatus}
      """ : """
      Failed: ${workflow.errorReport}
      exit status : ${workflow.exitStatus}
      """
   )
}

/*
========================================================================================
   THE END
========================================================================================
*/
