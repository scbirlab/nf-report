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
            nextflow run scbirlab/nf-report --organism_id <taxon ID> --chembl_db <SQLite file>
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
if ( !params.chembl_db ) {
   throw new Exception("!!! PARAMETER MISSING: --chembl_db must point to an uncompressed ChEMBL SQLite database.")
}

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
      ChEMBL SQLite DB     : ${params.chembl_db}
      TaxonKit DB          : ${params.taxonkit_db_url}
      gNOMAD version       : ${params.gnomad_version}
   parameters
      AFDB clusters data   : ${params.afdb_clusters}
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
   ChemblTox;
} from './modules/chembl/tox.nf'

include { 
   factorise_nmf;
} from './modules/nmf.nf'
include { 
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
   umaps_of_rbh_matrix;
   umaps_of_rbh_nmf;
} from './modules/umap.nf'
include { 
   StackTables;
   StackTables as stack_tables2;
   StackTables as stack_tables3;
   StackTables as stack_tables4;
   StackTables as stack_tables5;
   filter_target_list;
   make_rbh_matrix;
   merge_tox_gnomad;
   MergeTables;
   MergeTables as merge_tables2;
   MergeTables as merge_tables3;
   MergeTables as merge_tables4;
} from './modules/utils.nf'

include {
   Setup;
} from './workflows/setup.nf'
include {
   TargetInfo;
} from './workflows/targets.nf'
include {
   Orthology;
} from './workflows/orthology.nf'
include {
   OrthologSeqs;
   OrthologInfo;
} from './workflows/orthologs.nf'
include {
   OrthologTaxonomy;
   TargetTaxonomy;
} from './workflows/taxonomy.nf'
include {
   CompoundInfo;
   InteractionInfo;
} from './workflows/compounds.nf'


workflow {

   setup = Setup()

   ortholog_tax_ch = OrthologTaxonomy(
      setup.sample_sheet_ch,
      setup.taxonkit_db,
   )

   target_tax_ch = TargetTaxonomy(
      setup.chembl_version,
      setup.chembl_db,
      setup.taxonkit_db,
   )

   targets = TargetInfo(
      setup.chembl_version,
      setup.chembl_db,
   )

   if ( !params.test && params.fetch_tox ) {

      ChemblTox(
         Channel.value( params.tox_cell_lines ),
         setup.chembl_version,
         setup.chembl_db,
      )

      merge_tox_gnomad(
         targets.targets,
         targets.proteins,
         ChemblTox.out.main,
         setup.gnomad,
         Channel.value( "inner" ),
      )
      
   }

   ortholog_seq_ch = OrthologSeqs(
      setup.sample_sheet_ch,
   )

   orthology_ch = Orthology(
      targets.targets,
      targets.proteins,
      ortholog_seq_ch,
   )

   orthologs = OrthologInfo(
      orthology_ch,
      ortholog_seq_ch,
   )

   if ( params.inhibitors ) {

      interaction_ch = InteractionInfo(
         targets.proteins,
         orthology_ch,
         setup.chembl_version,
         setup.chembl_db,
      )
      compound_ch = CompoundInfo(
         interaction_ch,
         setup.chembl_version,
         setup.chembl_db,
         setup.unichem_db,
      )
      
   }

   // SummarizeOrthology(
   //    RankHits.out.collect { v -> v[-1] }
   //       .combine(
   //          OrthologInfo.out.collect { v -> v[-1] },
   //       ),
   // )

   // stack_tables4.out
   //    .combine( TaxonRanks.out )
   //    | make_rbh_matrix

   // make_rbh_matrix.out.matrix
   //    | factorise_nmf

   // factorise_nmf.out.factors
   //    .combine(make_rbh_matrix.out.row_data, by: 0)
   //    .combine(make_rbh_matrix.out.col_data, by: 0)
   //    | (
   //       umaps_of_rbh_nmf
   //       & silhouette_nmf
   //    )

   // make_rbh_matrix.out.matrix
   //    .combine(make_rbh_matrix.out.row_data, by: 0)
   //    .combine(make_rbh_matrix.out.col_data, by: 0)
   //    | (
   //       umaps_of_rbh_matrix 
   //       & silhouette
   //    )

   // FindCoverageCutoff(
   //    stack_tables4.out
   //       .combine( make_rbh_matrix.out.table, by: 0 ),
   //    Channel.value( params.coverage_cutoff_fallback ),
   // )

   // stack_tables4.out
   //    .combine( FindCoverageCutoff.out.cutoff, by: 0 )
   //    .combine( TaxonRanks.out )
   //    | describe_provenance

   // if ( params.inhibitors ) {

   //    fetch_species_gene_names.out
   //       .combine( FindCoverageCutoff.out.cutoff.map { v -> v[1] } )
   //       .set { all_targets }
   //    filter_target_list(
   //       all_targets,
   //       Channel.value( params.min_loeuf ),
   //       Channel.value( params.min_identity ),
   //    )   

   //    filter_target_list.out
   //       .splitCsv( header: true, sep: '\t', elem: 1 )
   //       .map { v -> tuple( v[1].target_accession.split("\\|")[1], v[0] ) }  // uniprot_id, ID
   //       .unique()
   //       .combine( id_to_uniprot_to_chembl, by: 0 )  // uniprot_id, ID, chembl_id
   //       .map { v -> tuple( v[1], v[-1] ) }  // ID, chembl_id
   //       .unique()
   //       .map { v -> v[-1] }
   //       .unique()
   //       .set { chembl_targets_conserved }

   //    ( params.test ? chembl_targets_conserved.take(3) : chembl_targets_conserved )
   //       .toSortedList()
   //       .flatten()
   //       .buffer( 
   //          size: params.batch_size, 
   //          remainder: true,
   //       )
   //       .set { query_targets }

   //    fetch_chembl_inhibitors(
   //       query_targets,
   //       chembl_version,
   //       chembl_db,
   //       Channel.value( params.min_pchembl ),
   //    )

   //    FetchChemblMechanisms(
   //       chembl_version,
   //       chembl_db,
   //    )

   //    StackTables(
   //       fetch_chembl_inhibitors.out
   //          .map { v -> tuple( "all", v[-1] ) }
   //          .groupTuple( by: 0 ),
   //       Channel.value( false ),
   //       Channel.value( false ),
   //    )
   //    StackTables.out
   //       .map { v -> v[-1] }
   //       .tap { inhibitor_table }
   //       .splitCsv( 
   //          header: true, 
   //          sep: '\t', 
   //          elem: 1, 
   //          by: 1,
   //       )
   //       .set { inhibitors }

   //    ( params.test ? inhibitors.take(3) : inhibitors )
   //       .map { v -> tuple( v.target_chembl_id, v.molecule_chembl_id ) }
   //       .set { inhibitors_by_target }

   //    fetch_pubchem_id(
   //       inhibitors_by_target
   //          .map { v -> v[-1] }
   //          .toSortedList()
   //          .flatten()
   //          .buffer( 
   //             size: Math.min( params.batch_size, ( params.test ? 10 : 1000 ) ), 
   //             remainder: true,
   //          ),
   //       chembl_version,
   //       chembl_db,
   //    )
   //       | fetch_vendors

   //    stack_tables2(
   //       fetch_vendors.out
   //          .map { v -> tuple( "all", v[1] ) }
   //          .unique()
   //          .groupTuple( by: 0 ) , // mol chembl id, target chembl id
   //       Channel.value( false ),
   //       Channel.value( false ),
   //    )

   //    stack_tables2.out
   //       .combine( inhibitor_table )
   //       .set { inhib_to_target }

   //    merge_tables3(
   //       inhib_to_target,
   //       Channel.value( "inner" ),
   //       Channel.value( false ),
   //       Channel.value( false ),
   //    )
   //    merge_tables4(
   //       fetch_species_gene_names.out
   //          .combine(
   //             merge_tables3.out,
   //             by: 0,
   //          ),
   //       Channel.value( "inner" ),
   //       Channel.value( "inhibitors-with-targets" ),
   //       Channel.value( "tsv" ),
   //    )

   //    stack_tables3(
   //       merge_tables3.out
   //          .groupTuple( by: 0 ),
   //       Channel.value( "inhibitors" ),
   //       Channel.value( "tsv" ),
   //    )

   // }
   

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
