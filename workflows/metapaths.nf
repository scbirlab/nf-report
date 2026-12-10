include {
   CompileMetapathSpec;
   GenerateMetapathFeatures;
} from '../modules/metapaths.nf'


workflow MetaPaths {

    take:
    orthology_ch
    interaction_ch
    metapath_spec
    targets
    proteins

    main:
    CompileMetapaths(
        Channel.value( file(
            params.metapath_spec,
            checkIfExists: true,
        ) ),
        Channel.value( file(
            "${projectDir}/bin/py/compile-metapaths.py",
            checkIfExists: true,
        ) ),
        Channel.value( params.metapath_tier ),
        Channel.value( params.min_pchembl ),
    )

    interaction_input = params.inhibitors
        ? interaction_ch
        : Channel.value( file( 
            "${projectDir}/assets/placeholder"
        ) )

    essentiality_input = Channel.value(
        params.essentiality
        ? file( params.essentiality, checkIfExists: true )
        : file( "${projectDir}/assets/placeholder" )
    )

    GenerateMetapathFeatures(
        orthology_ch,
        metapath_spec,
        targets,
        proteins,

        interaction_input,
        essentiality_input,

        Channel.value( file(
            "${projectDir}/bin/py/generate-metapath-features.py",
            checkIfExists: true,
        )),
        Channel.value( file(
            "${projectDir}/bin/py/metapath_features.py",
            checkIfExists: true,
        ) ),
        Channel.value( file(
            "${projectDir}/bin/py/metapath_relations.py",
            checkIfExists: true,
        ) ),

        Channel.value( params.inhibitors ),
        Channel.value( params.essentiality != null ),
    )

    GenerateSourceAttributes(
        targets,
        proteins,
        interaction_input,
        Channel.value( file(
            "${projectDir}/bin/py/generate-source-attributes.py"),
            checkIfExists: true,
        ),
        Channel.value( params.inhibitors ),
    )

    emit:
    source_attr = GenerateSourceAttributes.out
    metapaths = GenerateMetapathFeatures.out.features
    
}
