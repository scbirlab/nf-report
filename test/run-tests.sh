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

# Exercise the ChEMBL SQL modules directly, including compound and toxicity paths.
rm -f "$script_dir/work/chembl-smoke-outputs/checks/fixture-ok.txt"
nextflow run "$script_dir/chembl-smoke.nf" $docker_flag \
    -c "$script_dir/../nextflow.config" \
    -work-dir "$script_dir/work/chembl-smoke" \
    --outputs "$script_dir/work/chembl-smoke-outputs" \
    --chembl_db "$chembl_db"
test -f "$script_dir/work/chembl-smoke-outputs/checks/fixture-ok.txt"

# Examples without sample sheet
nextflow run "$script_dir"/.. \
    -resume $docker_flag \
    -work-dir "$script_dir"/work \
    -with-dag "$script_dir"/dag.html\
    --outputs "$script_dir"/output-83332 \
    --chembl_db "$chembl_db" \
    --organism_id 83332 --test

# Examples with sample sheet
cd "$script_dir"/sheet
nextflow run ../.. \
    -resume $docker_flag \
    -work-dir "$script_dir"/work \
    -with-dag "$script_dir"/dag2.html\
    --chembl_db "$chembl_db" --test
cd "$start_dir"
