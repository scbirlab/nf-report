#!/usr/bin/env bash

set -exuo pipefail

MODE=${1:-no}
script_dir="$(readlink -f $(dirname $0))"
start_dir="$(pwd)"

if [ "$MODE" == "gh" ]
then
    docker_flag='-profile gh'
elif [ "$MODE" == "crick" ]
then
    docker_flag='-profile standard'
    module load Singularity Nextflow Java
else
    docker_flag='-profile local'
fi

# Generate a tiny synthetic ChEMBL database
mkdir -p "$script_dir/work/fixtures"
chembl_db="$script_dir/work/fixtures/chembl-fixture.db"
python3 "$script_dir/create_chembl_fixture.py" "$chembl_db" --fetch-sequences

# Small synthetic UniChem database.
# Avoid scanning the complete bundled reference tables in CI.
unichem_db="$script_dir/work/fixtures/unichem"
mkdir -p "$unichem_db"

printf '%s\n' \
    $'unichem_source_id\tunichem_source_name\tunichem_source_is_vendor' \
    $'2\tFixture vendor\ttrue' \
    > "$unichem_db/sources.tsv"

printf '%s\n' \
    $'molecule_chembl_id\tunichem_source_compound_id' \
    $'CHEMBL900000011\tFIXTURE-CHILD' \
    $'CHEMBL900000012\tFIXTURE-PARENT' \
    $'CHEMBL900000013\tFIXTURE-OTHER' \
    | gzip -n > "$unichem_db/src1src2.txt.gz"

protein_outputs="$script_dir/work/metapaths-protein-only"
molecular_outputs="$script_dir/work/metapaths-molecular"

# Do not allow stale published files to satisfy output checks.
rm -rf "$protein_outputs" "$molecular_outputs"


# Exercise the ChEMBL SQL modules directly, including compound and toxicity paths.
rm -f "$script_dir/work/chembl-smoke-outputs/checks/fixture-ok.txt"
nextflow run "$script_dir/chembl-smoke.nf" $docker_flag \
    -c "$script_dir/../nextflow.config" \
    -work-dir "$script_dir/work/chembl-smoke" \
    --outputs "$script_dir/work/chembl-smoke-outputs" \
    --chembl_db "$chembl_db"
test -f "$script_dir/work/chembl-smoke-outputs/checks/fixture-ok.txt"

# Single-organism input: metapaths without molecular interactions.
nextflow run "$script_dir"/.. \
    -resume $docker_flag \
    -work-dir "$script_dir"/work \
    -with-dag "$script_dir"/dag.html \
    --outputs "$protein_outputs" \
    --chembl_db "$chembl_db" \
    --organism_id 83332 \
    --metapaths \
    --test

protein_partition="$protein_outputs/metapaths/observed/ortholog_taxon_id=83332"

test -s "$protein_partition/target_protein_to_ortholog_taxon.parquet"
test -s "$protein_partition/partition.tsv"
test ! -e "$protein_partition/molecule_parent_to_ortholog_taxon.parquet"

# Sample-sheet input: parent-molecule metapaths with essentiality.
cd "$script_dir"/sheet

nextflow run ../.. \
    -resume $docker_flag \
    -work-dir "$script_dir"/work \
    -with-dag "$script_dir"/dag2.html \
    --outputs "$molecular_outputs" \
    --chembl_db "$chembl_db" \
    --unichem_db "$unichem_db" \
    --essentiality "$script_dir/fixtures/essentiality.tsv" \
    --inhibitors \
    --metapaths \
    --test

molecular_partition="$molecular_outputs/metapaths/observed/ortholog_taxon_id=83332"

test -s "$molecular_partition/target_protein_to_ortholog_taxon.parquet"
test -s "$molecular_partition/molecule_parent_to_ortholog_taxon.parquet"
test -s "$molecular_partition/partition.tsv"

cd "$start_dir"
