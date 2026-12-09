include { ChemblDatabaseInfo } from '../modules/chembl/database.nf'
include { 
   Gnomad;
} from '../modules/gnomad.nf'
include { 
   TaxonkitDB;
} from '../modules/taxonkit.nf'

workflow Setup {

    main:
    chembl_db = Channel.value( file( 
        params.chembl_db, 
        checkIfExists: true,
     ) )
     
    ChemblDatabaseInfo(
        chembl_db,
    )

    unichem_db = Channel.value( 
        params.unichem_db 
        ? file( params.unichem_db, checkIfExists: true ) 
        : file( "${projectDir}/assets/placeholder" )  // must exist: some processes stage it with stageInMode 'link'
    )

    if ( params.sample_sheet ) {

        sample_sheet_ch = Channel.fromPath( 
            params.sample_sheet,
            checkIfExists: true, 
        )
            .collectFile( 
                name: "sample-sheet.csv", 
                storeDir: "${params.outputs}/sample-sheet",
            )

    }

    else {

        sample_sheet_ch = Channel.of( "organism_id\n${params.organism_id}\n" )
            .collectFile( 
                name: "sample-sheet.csv", 
                storeDir: "${params.outputs}/sample-sheet",
            )
    }

    Channel.of( params.gnomad_version )
      | Gnomad

    TaxonkitDB(
      Channel.of( params.taxonkit_db_url ),
    )

    emit:
    sample_sheet_ch
    chembl_db
    unichem_db
    chembl_version = ChemblDatabaseInfo.out.version
    gnomad = Gnomad.out.table
    taxonkit_db = TaxonkitDB.out

}