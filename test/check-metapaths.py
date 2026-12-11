"""Check the actual outputs of the Nextflow metapath smoke tests."""

import csv
import sys
from pathlib import Path

import polars as pl


TAXON = 83332
EXPECTED_PARENTS = {
    "CHEMBL900000012",
    "CHEMBL900000013",
}


def check_table(path, source_key):

    assert path.is_file(), f"Missing output: {path}"

    df = pl.read_parquet(path)
    keys = [source_key, "ortholog_taxon_id"]

    assert df.height > 0, f"Empty output: {path}"

    assert not any(
        df[key].null_count() for key in keys
    ), f"Null keys: {path}"

    assert not df.select(keys).is_duplicated().any(), (
        f"Duplicate keys: {path}"
    )

    assert df["ortholog_taxon_id"].unique().to_list() == [TAXON]

    assert df["n_orthologs__all"].null_count() == 0
    assert df["n_orthologs__all"].min() >= 1

    print(f"Validated {path}: {df.shape}")

    return df


def check_partition(path, interactions, essentiality):

    with path.open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))

    assert len(rows) == 1
    row = rows[0]

    assert int(row["ortholog_taxon_id"]) == TAXON
    assert row["search_task_succeeded"].lower() == "true"

    assert row["interactions_supplied"].lower() == str(
        interactions
    ).lower()

    assert row["essentiality_supplied"].lower() == str(
        essentiality
    ).lower()

    assert int(row["n_search_sequences"]) > 0
    assert int(row["n_component_records_searched"]) > 0

    expected_annotations = 2 if essentiality else 0

    assert int(
        row["n_resolved_essentiality_annotations"]
    ) == expected_annotations

    assert len(row["plan_digest"]) == 64
    assert len(row["sql_digest"]) == 64

    print(f"Validated partition: {path}")


def partition(root, name):

    return (
        root
        / name
        / "metapaths"
        / "observed"
        / f"ortholog_taxon_id={TAXON}"
    )


def main():

    root = Path(sys.argv[1])

    protein = partition(root, "metapaths-protein-only")
    molecular = partition(root, "metapaths-molecular")

    protein_filename = "target_protein_to_ortholog_taxon.parquet"
    parent_filename = "molecule_parent_to_ortholog_taxon.parquet"

    check_table(
        protein / protein_filename,
        "target_protein_uniprot_id",
    )

    assert not (protein / parent_filename).exists()

    check_partition(
        protein / "partition.tsv",
        interactions=False,
        essentiality=False,
    )

    annotated_proteins = check_table(
        molecular / protein_filename,
        "target_protein_uniprot_id",
    )

    # Confirm that known essentiality is reflected in the features.
    for label in ("essential", "nonessential"):
        column = f"n_orthologs__essentiality_{label}"
        assert annotated_proteins[column].drop_nulls().len() > 0

    parents = check_table(
        molecular / parent_filename,
        "molecule_parent_chembl_id",
    )

    # Parent identifiers, not the original reported molecule IDs.
    observed = set(parents["molecule_parent_chembl_id"])
    assert observed == EXPECTED_PARENTS, observed

    check_partition(
        molecular / "partition.tsv",
        interactions=True,
        essentiality=True,
    )

    print("Metapath integration checks passed")


if __name__ == "__main__":
    main()
