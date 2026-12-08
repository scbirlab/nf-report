include { user_agent } from '../snippets.nf'

process ChemblStatus {

    tag "${date}"

    errorStrategy "retry"  // sometimes doesn't respond
    maxRetries 4

    publishDir( 
        "${params.outputs}/info", 
        mode: 'copy'
    )

    input:
    val date

    output:
    env 'chembl_version', emit: version
    path 'chembl_version.json', emit: info

    script:
    """
    set +x
    curl -v \\
        ${user_agent()} \\
        -H 'Accept: application/json' \\
        https://www.ebi.ac.uk/chembl/api/data/status.json \\
    > chembl_version.json
    chembl_version=\$(jq -r '.chembl_db_version' < chembl_version.json)
    echo \$chembl_version

    """

}
