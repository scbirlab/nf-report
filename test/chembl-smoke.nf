nextflow.enable.dsl = 2

include { 
    FetchChemblTargets; 
    FetchChemblProteins; 
} from '../modules/chembl/targets.nf'
include { ChemblTargetTaxonomy } from '../modules/chembl/taxonomy.nf'
include { 
    ChemblAssayCmpds; 
    ChemblMechanisms; 
    SummarizeInteractions;
} from '../modules/chembl/interactions.nf'
include { MoleculeInfo } from '../modules/chembl/molecules.nf'
include { ChemblTox } from '../modules/chembl/tox.nf'
include { ChemblDatabaseInfo } from '../modules/chembl/database.nf'


process CheckChemblFixture {

    publishDir "${params.outputs}/checks", mode: 'copy'
    
    errorStrategy 'terminate'
    
    input:
    path targets
    path proteins
    path taxonomy
    path assays
    path mechanisms
    path interactions
    path molecules
    path toxicity
    path provenance

    output:
    path 'fixture-ok.txt'

    script:
    """
    set -euo pipefail
    python3 - <<'PY'
    import csv
    import gzip
    import json
    from pathlib import Path
    import polars as pl

    with open('${provenance}') as f:
        metadata = json.load(f)
    assert metadata['chembl_db_version'] == 'ChEMBL_FIXTURE'
    assert metadata['creation_date'] == '2000-01-01'
    assert metadata['comments'] == 'Synthetic CI fixture, not a ChEMBL release'
    assert metadata['version_source'] == 'sqlite:version.name'

    def rows(path):
        if Path(path).is_dir():
            return pl.read_parquet(
                f'{path}/**/*.parquet', 
                hive_partitioning=True,
            ).to_dicts()
        if path.endswith('.parquet'):
            return pl.read_parquet(path).to_dicts()
        opener = gzip.open if path.endswith('.gz') else open
        with opener(path, 'rt') as f:
            return list(csv.DictReader(f, delimiter='\\t'))

    def flag(value):
        return str(value).lower() in ('true', '1')

    a, b, ab = ('CHEMBL900000001', 'CHEMBL900000002', 'CHEMBL900000003')
    compound, parent, mechanism_only = ('CHEMBL900000011', 'CHEMBL900000012', 'CHEMBL900000013')
    targets = {r['target_chembl_id']: r for r in rows('${targets}')}
    assert set(targets) == {a, b, ab}, targets
    assert targets[ab]['target_type'] == 'PROTEIN COMPLEX'
    assert flag(targets[ab]['target_is_mechanism'])
    assert flag(targets[b]['target_is_mechanism'])
    assert not flag(targets[a]['target_is_mechanism'])

    proteins = rows('${proteins}')
    pairs = {(r['target_chembl_id'], r['target_protein_uniprot_id']) for r in proteins}
    assert pairs == {(a, 'P9WQK7'), (b, 'P9WGG3'), (ab, 'P9WQK7'), (ab, 'P9WGG3')}, pairs
    assert len(proteins) == len(pairs)
    protein_a = next(r for r in proteins if r['target_chembl_id'] == a)
    assert set(protein_a['target_protein_gene_symbols'].split(';')) == {'fixtureA', 'fixtureAliasA'}
    assert protein_a['target_protein_go_process_ids'] == 'GO:9000001'
    assert {int(r['target_taxon_id']) for r in rows('${taxonomy}')} == {83332, 9606}

    assays = rows('${assays}')
    assert {int(r['interaction_activity_id']) for r in assays} == {1, 3}, assays
    mechanisms = rows('${mechanisms}')
    assert {int(r['interaction_mechanism_id']) for r in mechanisms} == {1, 2}, mechanisms

    interactions = rows('${interactions}')
    by_pair = {(r['target_chembl_id'], r['molecule_chembl_id']): r for r in interactions}
    assert set(by_pair) == {(a, compound), (ab, compound), (b, mechanism_only)}, by_pair
    assert len(by_pair) == len(interactions)
    for row in interactions:
        assert int(row['molecule_parent_chembl_id'][6:]) % ${params.molecule_buckets} == row['molecule_bucket']
        assert int(row['target_chembl_id'][6:]) % ${params.target_buckets} == row['target_bucket']
    assert float(by_pair[a, compound]['interaction_pchembl_max']) == 7.0
    assert flag(by_pair[ab, compound]['interaction_from_assay'])
    assert flag(by_pair[ab, compound]['interaction_is_mechanism'])
    assert flag(by_pair[b, mechanism_only]['interaction_is_mechanism'])
    assert not flag(by_pair[b, mechanism_only]['interaction_from_assay'])

    molecules = {r['molecule_chembl_id']: r for r in rows('${molecules}')}
    assert set(molecules) == {compound, mechanism_only}
    assert molecules[compound]['molecule_parent_chembl_id'] == parent
    assert all(m in molecules for _, m in by_pair)

    toxicity = rows('${toxicity}')
    assert {r['target_chembl_id'] for r in toxicity} == {a, b}, toxicity
    assert all(r['molecule_chembl_id'] == compound for r in toxicity)
    assert any(r['molecule_target_measurement'] == 'Ki' for r in toxicity)
    PY
    touch fixture-ok.txt
    """
}

workflow {
    db = Channel.value(file(params.chembl_db, checkIfExists: true))
    ChemblDatabaseInfo(
        db,
    )
    version = ChemblDatabaseInfo.out.version

    FetchChemblTargets(version, db, Channel.value(params.target_buckets))
    FetchChemblProteins(version, db, Channel.value(params.target_buckets))
    ChemblTargetTaxonomy(version, db)
    targets = FetchChemblTargets.out.map { v -> v[1] }
    proteins = FetchChemblProteins.out.map { v -> v[1] }

    ChemblAssayCmpds(targets, Channel.value('target_chembl_id'), version, db, Channel.value(0.0))
    ChemblMechanisms(version, db)
    SummarizeInteractions(
        ChemblAssayCmpds.out, 
        ChemblMechanisms.out, db,
        Channel.value(params.molecule_buckets), 
        Channel.value(params.target_buckets)
    )
    MoleculeInfo(SummarizeInteractions.out, Channel.value('molecule_chembl_id'), version, db)
    ChemblTox(Channel.value(['HCT116']), version, db)

    CheckChemblFixture(
        targets, proteins, ChemblTargetTaxonomy.out,
        ChemblAssayCmpds.out, ChemblMechanisms.out, SummarizeInteractions.out,
        MoleculeInfo.out, ChemblTox.out.main, ChemblDatabaseInfo.out.info,
    )
}
