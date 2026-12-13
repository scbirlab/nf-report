#!/usr/bin/env bash

set -exuo pipefail

MODE=${1:-no}
script_dir="$(readlink -f $(dirname $0))"
start_dir="$(pwd)"

if [ "$MODE" == "gh" ]
then
    export NXF_CONTAINER_ENGINE=docker
    # export NXF_DOCKER_OPTS="-u $(id -u):$(id -g)"
    docker_flag='-profile gh'
elif [ "$MODE" == "crick" ]
then 
    export SINGULARITY_FAKEROOT=1
    export NXF_CONTAINER_ENGINE=singularity
    docker_flag='-profile standard'
    module load Singularity Nextflow
else
    docker_flag=''
fi

# Examples without sample sheet
# nextflow run "$script_dir"/.. \
#     -resume $docker_flag \
#     -work-dir "$script_dir"/work \
#     --outputs "$script_dir"/output-83332 \
#     --chembl_db "$script_dir"/db/chembl_36_sqlite/chembl_36.db \
#     --organism_id 83332 #--test

# Examples with sample sheet
cd "$script_dir"/sheet
nextflow run ../.. \
    -resume $docker_flag \
    -work-dir "$script_dir"/work \
    -with-dag "$script_dir"/sheet/dag.html \
    --plots \
    --test \
    --inhibitors \
    --metapaths \
    --fetch_tox \
    --afdb_clusters "$script_dir"/db/afdb_cluster/v3/1-AFDBClusters-entryId_repId_taxId.tsv.gz \
    --chembl_db "$script_dir"/db/chembl_36_sqlite/chembl_36.db
cd "$start_dir"
