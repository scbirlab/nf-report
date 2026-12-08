process TaxonkitDB {

    tag "${url}"

    publishDir( 
        "${params.outputs}/taxonomy/taxonkit", 
        mode: 'copy',
    )

    input:
    val url

    output:
    path '.taxonkit'

    script:
    """
    set -euxo pipefail
    
    curl -v "${url}" -o taxdump.tar.gz
    tar -zxvf taxdump.tar.gz

    mkdir .taxonkit
    mv names.dmp nodes.dmp delnodes.dmp merged.dmp .taxonkit
    rm *.{dmp,prt,txt}

    """
}


process TaxonRanks {

    tag "${table}"

    publishDir( 
        "${params.outputs}/taxonomy/taxonkit",
        mode: 'copy',
        saveAs: { v -> "${args.dir}/${v}" }

    )

    input:
    tuple path( table ), path( taxonkit_db )
    val args
    
    output:
    path "taxonomy.csv"

    script:
    """
    set -euox pipefail

    tax_id_col=\$(head -n1 "${table}" | tr ${args.sep} \$'\\n' | grep -nxF "${args.col}" | cut -d: -f1)

    head -n1 "${table}" \
    | awk -F${args.sep} -v OFS=, -v col="\$tax_id_col" '
        { 
            print \$col, "domain", "kingdom", "phylum", "class", "order", "family", "genus", "species", "subspecies", "strain"
        }
        ' \
    > "taxonomy.csv"

    tail -n+2 "${table}" \
    | cut -f"\$tax_id_col" -d${args.sep} \
    | sort -u -n \
    | taxonkit reformat \
        --data-dir "${taxonkit_db}" \
        --threads "${task.cpus}" \
        -I 1 \
        --pseudo-strain \
        -f '{d},{K},{p},{c},{o},{f},{g},{s},{S},{t}' \
    | tr \$'\\t' , \
    >> "taxonomy.csv"

    """
}
