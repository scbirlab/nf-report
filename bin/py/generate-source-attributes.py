#!/usr/bin/env python

import argparse
from pathlib import Path

import polars as pl


def scan(path):
    return pl.scan_csv(
        path,
        separator="\t",
        infer_schema=False,
        null_values=["", "NA"],
    )


def count_distinct(column):
    return pl.col(column).drop_nulls().n_unique()


def main():
    parser = argparse.ArgumentParser()

    parser.add_argument("--targets", required=True)
    parser.add_argument("--components", required=True)
    parser.add_argument("--interactions")

    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("."),
    )

    args = parser.parse_args()

    output = args.output_dir
    output.mkdir(parents=True, exist_ok=True)

    targets = scan(args.targets).select(
        "target_chembl_id",
    ).unique()

    components = scan(args.components).select(
        "target_chembl_id",
        "target_protein_component_id",
        "target_protein_uniprot_id",
    ).unique()

    target_attributes = (
        targets
        .join(
            components,
            on="target_chembl_id",
            how="left",
            validate="1:m",
        )
        .group_by("target_chembl_id")
        .agg(
            count_distinct("target_protein_component_id")
            .alias("n_components"),

            count_distinct("target_protein_uniprot_id")
            .alias("n_target_proteins"),
        )
    )

    target_attributes.sink_csv(
        output / "target_attributes.tsv.gz",
        separator="\t",
        compression="gzip",
    )

    if args.interactions is None:
        return

    interactions = (
        scan(args.interactions)
        .select(
            "molecule_chembl_id",
            "target_chembl_id",
            "interaction_is_mechanism",
            "interaction_mechanism_is_inhibitor",
        )
        .join(
            targets,
            on="target_chembl_id",
            how="semi",
        )
        .with_columns(
            pl.col(
                "interaction_is_mechanism",
                "interaction_mechanism_is_inhibitor",
            )
            .str.to_lowercase()
            .replace_strict(
                {
                    "true": True,
                    "false": False,
                    None: None,
                },
                return_dtype=pl.Boolean,
            )
        )
    )

    molecule_attributes = (
        interactions
        .join(
            components,
            on="target_chembl_id",
            how="left",
        )
        .group_by("molecule_chembl_id")
        .agg(
            count_distinct("target_chembl_id")
            .alias("n_targets"),

            count_distinct("target_protein_uniprot_id")
            .alias("n_target_proteins"),

            pl.col("target_chembl_id")
            .filter(
                pl.col("interaction_is_mechanism")
                .fill_null(False)
            )
            .n_unique()
            .alias("n_mechanism_targets"),

            pl.col("target_chembl_id")
            .filter(
                pl.col("interaction_mechanism_is_inhibitor")
                .fill_null(False)
            )
            .n_unique()
            .alias("n_inhibitory_targets"),
        )
    )

    molecule_attributes.sink_csv(
        output / "molecule_attributes.tsv.gz",
        separator="\t",
        compression="gzip",
    )


if __name__ == "__main__":
    main()
