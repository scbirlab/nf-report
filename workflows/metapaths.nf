include {
    CompileMetapaths;
    GenerateMetapathSQL;
    GenerateMetapathFeatures;
    GenerateSourceAttributes;
} from '../modules/metapaths.nf'


workflow MetaPaths {

    take:
    orthology_ch
    search_manifest
    interaction_ch
    targets
    proteins
    metapath_spec

    main:
    CompileMetapaths(
        metapath_spec,
        Channel.value( file(
            "${projectDir}/bin/py/compile-metapaths.py",
            checkIfExists: true,
        ) ),
        Channel.value( params.min_pchembl ),
    )

    GenerateMetapathSQL(
        CompileMetapaths.out.plan.first(),
        Channel.value( file(
            "${projectDir}/bin/py/generate-metapath-sql.py",
            checkIfExists: true,
        ) ),
        Channel.value( file(
            "${projectDir}/bin/sql/metapath-relations.sql",
            checkIfExists: true,
        ) ),
        Channel.value( file(
            "${projectDir}/bin/sql/metapath-molecule-relations.sql",
            checkIfExists: true,
        ) ),
        Channel.value( file(
            "${projectDir}/bin/sql/metapath-setup.sql",
            checkIfExists: true,
        ) ),
        Channel.value( file(
            "${projectDir}/bin/sql/metapath-partition.sql",
            checkIfExists: true,
        ) ),
        Channel.value( params.inhibitors ),
    )

    interaction_input = params.inhibitors
        ? interaction_ch.first()
        : Channel.value( file(
            "${projectDir}/assets/placeholder",
            checkIfExists: true,
        ) )

    essentiality_input = Channel.value(
        params.essentiality
        ? file(
            params.essentiality,
            checkIfExists: true,
        )
        : file(
            "${projectDir}/assets/empty-essentiality.tsv",
            checkIfExists: true,
        )
    )

    GenerateMetapathFeatures(
        orthology_ch,
        GenerateMetapathSQL.out.sql.first(),
        targets,
        proteins,
        interaction_input,
        essentiality_input,
        search_manifest,
        Channel.value( params.inhibitors ),
        Channel.value( params.essentiality != null ),
        Channel.value( params.diamond_max_hits ),
    )

    GenerateSourceAttributes(
        targets,
        proteins,
        interaction_input,
        Channel.value( file(
            "${projectDir}/bin/py/generate-source-attributes.py",
            checkIfExists: true,
        ) ),
        Channel.value( params.inhibitors ),
    )

    emit:
    source_attr = GenerateSourceAttributes.out
    metapaths = GenerateMetapathFeatures.out.features
    metadata = GenerateMetapathFeatures.out.metadata
    plan = CompileMetapaths.out.plan
    sql = GenerateMetapathSQL.out.sql

}