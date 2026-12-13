#!/usr/bin/env python

import argparse
import hashlib
import json
from pathlib import Path

import polars as pl


A = "target_protein_uniprot_id"
S = "target_protein_sequence"
T = "target_protein_taxon_id"
C = "target_protein_current_uniprot_id"
Q = "target_protein_search_id"
F = "target_protein_afdb_uniprot_id"

STATUS = "target_protein_accession_status"
CANDIDATES = "target_protein_candidate_uniprot_ids"
RELEASE = "target_protein_uniprot_release"
AVAILABLE = "target_protein_sequence_available"
SEQ_MATCH = "target_protein_sequence_matches"
TAX_MATCH = "target_protein_taxon_matches"

ACCESSION_PATTERN = (
    r"^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]"
    r"|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})$"
)


def read_table(path):
    if isinstance(path, str):
        source = Path(path)
        if source.is_dir() or source.suffix == ".parquet":
            pattern = str(source / "**" / "*.parquet") if source.is_dir() else path
            return pl.read_parquet(
                pattern, 
                hive_partitioning=False,
            ).with_columns(
                pl.all().cast(pl.String)
            )
    return pl.scan_csv(
        path,
        separator="\t",
        infer_schema=False,
    ).collect()


def norm_sequence(column):
    return (
        pl.col(column)
        .str.replace_all(r"\s+", "")
        .str.to_uppercase()
        .replace("", None)
    )


def accession_table(proteins, mappings):

    # One row per original accession, not per ChEMBL target.
    local = (
        proteins
        .select(A, norm_sequence(S).alias(S), T)
        .filter(
            pl.col(A).is_not_null()
            & ~pl.col(A).is_in(["", "NA"])
        )
        .group_by(A)
        .agg(
            pl.col(S).drop_nulls().first(),
            pl.col(T).drop_nulls().first(),
            pl.col(S).drop_nulls().n_unique().alias("_n_sequences"),
            pl.col(T).drop_nulls().n_unique().alias("_n_taxa"),
            pl.col(T).is_not_null().all().alias("_taxon_complete"),
        )
    )

    conflicts = local.filter(
        (pl.col("_n_sequences") > 1)
        | (pl.col("_n_taxa") > 1)
    )#.collect()

    if conflicts.height:
        raise ValueError(f"Conflicting protein records:\n{conflicts}")

    collected_mappings = mappings#.collect()
    if collected_mappings[A].n_unique() != collected_mappings.height:
        raise ValueError("Non-unique UniProt accession mappings")

    if collected_mappings[RELEASE].drop_nulls().n_unique() > 1:
        raise ValueError("Mixed UniProt releases")

    df = local.join(
        mappings,
        on=A,
        how="left",
        validate="1:1",
    )

    missing = df.filter(
        pl.col(A).str.contains(ACCESSION_PATTERN)
        & pl.col(STATUS).is_null()
    )#.collect()

    if missing.height:
        raise ValueError(f"Missing accession resolutions:\n{missing}")

    df = df.with_columns(
        pl.col(STATUS).fill_null("unsupported"),
        norm_sequence("_current_sequence"),
        pl.col(S).is_not_null().alias(AVAILABLE),
    ).with_columns(
        (pl.col(S) == pl.col("_current_sequence")).alias(SEQ_MATCH),
        pl.when(pl.col("_taxon_complete"))
            .then(pl.col(T) == pl.col("_current_taxon_id"))
            .otherwise(None)
            .alias(TAX_MATCH),
        pl.col(CANDIDATES)
            .str.split(";")
            .list.len()
            .fill_null(0)
            .alias("target_protein_accession_mapping_count"),
        pl.col(S)
            .map_elements(
                lambda s: hashlib.sha256(s.encode("ascii")).hexdigest(),
                return_dtype=pl.String,
            )
            .alias("target_protein_sequence_sha256"),
    ).with_columns(
        pl.when(
            pl.col(C).is_not_null()
            & pl.col(SEQ_MATCH)
            & pl.col(TAX_MATCH)
        )
        .then(pl.col(C))
        .otherwise(None)
        .alias(F)
    )

    # Verified aliases share a search ID.
    # Prefer the current accession if it is present in ChEMBL;
    # otherwise use the first original accession.
    representatives = (
        df.filter(pl.col(F).is_not_null())
        .group_by(F)
        .agg(
            pl.col(A)
            .sort_by(
                [pl.col(A) == pl.col(F), pl.col(A)],
                descending=[True, False],
            )
            .first()
            .alias("_representative")
        )
    )

    return (
        df.join(
            representatives,
            on=F,
            how="left",
            validate="m:1",
        )
        .with_columns(
            pl.when(pl.col(AVAILABLE))
            .then(pl.coalesce("_representative", A))
            .otherwise(None)
            .alias(Q)
        )
        .select(
            A,
            C,
            CANDIDATES,
            STATUS,
            "target_protein_accession_mapping_count",
            SEQ_MATCH,
            TAX_MATCH,
            AVAILABLE,
            "target_protein_sequence_sha256",
            Q,
            F,
            RELEASE,
        )
        .sort(A)
    )


def fasta_input(proteins, test=False):

    proteins = proteins.with_columns(norm_sequence(S).alias(S))

    pairs = (
        proteins
        .select(Q, S)
        .drop_nulls()
        .unique()
        .sort(Q)
    )

    if pairs[Q].n_unique() != pairs.height:
        raise ValueError("Conflicting sequences for a search ID")

    invalid = pairs.filter(
        ~pl.col(Q).str.contains(r"^[A-Za-z0-9_.-]+$")
        | ~pl.col(S).str.contains(r"^[ACDEFGHIKLMNPQRSTVWYBXZJUO]+$")
    )

    if invalid.height:
        raise ValueError(f"Invalid FASTA records:\n{invalid}")

    selected = pairs.head(100) if test else pairs

    if not selected.height:
        raise ValueError("No searchable target protein sequences")

    fasta = selected.select(
        pl.format("chembl|{}|{}", pl.col(Q), pl.col(Q))
        .alias("name"),
        pl.col(S).alias("sequence"),
    )

    proteins = proteins.with_columns(
        pl.when(
            pl.col(A).is_null()
            | pl.col(A).is_in(["", "NA"])
        )
        .then(pl.col(S).is_not_null())
        .otherwise(
            pl.col(AVAILABLE)
            .cast(pl.String)
            .str.to_lowercase()
            == "true"
        )
        .alias(AVAILABLE)
    )

    manifest = (
        proteins
        .with_columns(
            pl.col(Q)
            .is_in(selected[Q].to_list())
            .fill_null(False)
            .alias("target_protein_in_search")
        )
        .with_columns(
            pl.when(pl.col("target_protein_in_search"))
            .then(pl.lit("included"))
            .when(pl.col(Q).is_not_null())
            .then(pl.lit("not_selected"))
            .when(
                pl.col(A).is_null()
                | pl.col(A).is_in(["", "NA"])
            )
            .then(pl.lit("no_accession"))
            .otherwise(pl.lit("no_sequence"))
            .alias("target_protein_search_status")
        )
        .select(
            "target_chembl_id",
            "target_protein_component_id",
            A,
            Q,
            AVAILABLE,
            "target_protein_in_search",
            "target_protein_search_status",
        )
    )

    return fasta, manifest


def main():

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "command",
        choices=["accession-table", "fasta-input"],
    )

    parser.add_argument("proteins")
    parser.add_argument("mappings", nargs="*")
    parser.add_argument("--test", action="store_true")

    args = parser.parse_args()

    proteins = read_table(args.proteins)

    if args.command == "accession-table":

        mapping = accession_table(
            proteins,
            read_table(args.mappings),
        )

        mapping.write_parquet(
            "protein-accessions.parquet",
            compression="zstd",
        )

        (
            mapping.group_by(STATUS, AVAILABLE)
            .len()
            .sort(STATUS, AVAILABLE)
            .write_csv(
                "accession-resolution-summary.tsv",
                separator="\t",
            )
        )

    else:

        fasta, manifest = fasta_input(proteins, args.test)

        fasta.write_csv(
            "fasta-input.tsv",
            separator="\t",
        )

        manifest.write_csv(
            "target-protein-search-manifest.tsv",
            separator="\t",
        )

        Path("sequence-validation-summary.json").write_text(
            json.dumps({
                "n_search_sequences": fasta.height,
                "test": args.test,
                "component_record_status_counts": (
                    manifest.group_by("target_protein_search_status")
                    .len()
                    .to_dicts()
                ),
            }, indent=2)
        )


if __name__ == "__main__":
    main()