#!/usr/bin/env python

import sys

from carabiner import print_err
import pandas as pd

PAIR_COLUMNS = ["target_protein_uniprot_id", "ortholog_uniprot_id"]
RANK_COLUMNS = [
    "target_taxon_id",
    "orthology_forward_rank",
    "orthology_reverse_rank",
    "orthology_forward_relative_bit_score",
    "orthology_reverse_relative_bit_score",
    "orthology_n_forward_hits",
    "orthology_forward_hit_limit_reached",
    "orthology_reverse_rank_uncertain",
    "orthology_is_best_forward_hit",
    "orthology_is_restricted_rbh",
    "orthology_is_pseudo_rbh",
]
COVERAGE_COLUMNS = [
    "orthology_geometric_coverage",
    "orthology_min_coverage",
    "orthology_length_ratio",
    "orthology_coverage_adjusted_identity",
]
AFDB_COLUMNS = [
    "target_protein_afdb_cluster_id",
    "ortholog_afdb_cluster_id",
    "orthology_afdb_same_cluster",
]


def _reverse_rank_uncertain(ranked: pd.DataFrame, score: str):
    # A hit (t, o) has an uncertain reverse rank when some target t2 from the same source
    # species reached the hit limit without reporting o, and the weakest score t2 did report
    # is not below the score of (t, o): the unreported alignment of t2 to o might then
    # outrank or tie it. Targets that did not reach the limit are complete.
    uncertain = pd.Series(False, index=ranked.index, dtype="boolean")
    uncertain[ranked["target_taxon_id"].isna()] = pd.NA
    capped = ranked.loc[ranked["orthology_forward_hit_limit_reached"].fillna(False).astype(bool)]
    if capped.empty:
        return uncertain
    weakest = (
        capped
        .groupby(["target_taxon_id", "target_protein_uniprot_id"])[score]
        .min()
        .reset_index()
        .sort_values(score, ascending=False)
    )
    for taxon, caps in weakest.groupby("target_taxon_id"):
        cap_targets = caps["target_protein_uniprot_id"].tolist()
        cap_scores = caps[score].tolist()
        in_taxon = ranked.loc[(ranked["target_taxon_id"] == taxon).fillna(False).astype(bool)]
        for _, group in in_taxon.groupby("ortholog_uniprot_id"):
            reporting = set(group["target_protein_uniprot_id"])
            ceiling = next(
                (s for t, s in zip(cap_targets, cap_scores) if t not in reporting),
                None,
            )
            if ceiling is not None:
                uncertain.loc[group.index] = (group[score] <= ceiling).to_numpy()
    return uncertain


def annotate_pseudo_rbh(ranked: pd.DataFrame) -> pd.Series:
    """Sequential score winners within each source taxon."""
    score = (
        "orthology_raw_score"
        if "orthology_raw_score" in ranked.columns
        else "orthology_bit_score"
    )

    groups = ["target_taxon_id"]

    if "ortholog_taxon_id" in ranked:
        groups.append("ortholog_taxon_id")

    known = ranked[groups].notna().all(axis=1)
    result = pd.Series(
        pd.NA,
        index=ranked.index,
        dtype="boolean",
    )

    result.loc[known] = False
    candidates = ranked.loc[
        known 
        & ranked[score].notna()
    ]
    winners = (
        candidates
        .sort_values(
            [
                score,
                "target_protein_uniprot_id",
                "ortholog_uniprot_id",
            ],
            kind="stable",
        )
        .groupby(
            groups + ["target_protein_uniprot_id"]
        )
        .tail(1)
        .groupby(
            groups + ["ortholog_uniprot_id"]
        )
        .tail(1)
    )

    result.loc[winners.index] = True
    return result


def rank_hits(
    hits: pd.DataFrame,
    taxon_map, 
    max_hits: int = 0
):
    # hits: DIAMOND hit table (one row per target-ortholog pair expected)

    # taxon_map: target_protein_uniprot_id -> target_taxon_id (may repeat, may have gaps)

    # max_hits: the --max-target-seqs used (0 = uncapped)

    # All ranks are conditional on the alignments DIAMOND reported. Ranks use raw_score
    # (an integer, so no rounding ties) when present, otherwise bit_score.
    # Ties share the best rank, so tied pairs are all kept.

    # forward_*: orthologs ranked for one target, within this proteome.
    # reverse_*: targets ranked for one ortholog, among targets of the SAME source species
    #   (ChEMBL targets only, not the whole source proteome). Undefined when the target has
    #   no taxon. A target mapped to several taxa appears once per taxon.

    hits = hits.drop(columns=[c for c in RANK_COLUMNS if c in hits])
    original_columns = list(hits.columns)
    score = "orthology_raw_score" if "orthology_raw_score" in hits.columns else "orthology_bit_score"

    hits = hits.assign(**{
        col: lambda x, c=col: pd.to_numeric(x[c])
        for col in {score, "orthology_bit_score"}
    })

    # One row per protein pair, keeping the best alignment if DIAMOND reported several
    if hits.duplicated(PAIR_COLUMNS).any():
        n_before = len(hits)
        hits = (
            hits
            .sort_values(score, ascending=False, kind="stable")
            .drop_duplicates(PAIR_COLUMNS)
            .sort_index()
        )
        print_err(f"[WARN] Dropped {n_before - len(hits)} repeated protein pairs")

    # Forward ranking belongs to the protein pair, so it is calculated before targets are
    # expanded to their source taxa
    forward = hits.groupby("target_protein_uniprot_id")
    hits = (
        hits
        .assign(
            orthology_forward_rank=forward[score].rank(method="min", ascending=False).astype("Int64"),
            orthology_forward_relative_bit_score=hits["orthology_bit_score"] / forward["orthology_bit_score"].transform("max"),
            orthology_n_forward_hits=forward[score].transform("size").astype("Int64"),
            orthology_forward_hit_limit_reached=lambda x: (max_hits > 0) & (x["orthology_n_forward_hits"] >= max_hits),
        )
    )

    # Keep every distinct (accession, taxon) mapping rather than choosing one
    taxon_map = (
        taxon_map
        [["target_protein_uniprot_id", "target_taxon_id"]]
        .dropna(subset=["target_taxon_id"])
        .drop_duplicates()
        .assign(target_taxon_id=lambda x: x["target_taxon_id"].astype("Int64"))
    )

    n_taxa = (
        taxon_map
        .groupby("target_protein_uniprot_id")
        ["target_taxon_id"]
        .nunique()
    )
    n_dupes = int((n_taxa > 1).sum())
    if n_dupes > 0:
        print_err(f"[INFO] {n_dupes} target accessions map to several taxa; keeping every mapping")
    
    ranked = (
        hits
        .merge(
            taxon_map, 
            on="target_protein_uniprot_id", 
            how="left",
        )
        .assign(target_taxon_id=lambda x: x["target_taxon_id"].astype("Int64"))  # nullable: hits can lack a taxon
    )
    n_untaxed = int(ranked["target_taxon_id"].isna().sum())
    if n_untaxed > 0:
        print_err(f"[WARN] {n_untaxed} hits have a target with no taxon; their reverse ranks are undefined")

    # Rows with an unknown taxon fall outside every group, so their reverse values are NA
    reverse = ranked.groupby(["ortholog_uniprot_id", "target_taxon_id"])
    ranked = (
        ranked
        .assign(
            orthology_reverse_rank=reverse[score].rank(method="min", ascending=False).astype("Int64"),
            orthology_reverse_relative_bit_score=ranked["orthology_bit_score"] / reverse["orthology_bit_score"].transform("max"),
            orthology_reverse_rank_uncertain=_reverse_rank_uncertain(ranked, score),
            orthology_is_best_forward_hit=(ranked["orthology_forward_rank"] == 1).astype("boolean"),
            # nullable: NA when this is a best hit whose reverse rank is unknown (no taxon)
            orthology_is_restricted_rbh=lambda x: x["orthology_is_best_forward_hit"].astype("boolean") & (x["orthology_reverse_rank"] == 1),
            orthology_is_pseudo_rbh=annotate_pseudo_rbh(ranked),
        )
    )
    return ranked[original_columns + RANK_COLUMNS]


def rank_hits_with_aliases(
    hits: pd.DataFrame,
    taxon_map: pd.DataFrame,
    aliases: pd.DataFrame,
    max_hits: int = 0
):

    original = "target_protein_uniprot_id"
    search_id = "target_protein_search_id"
    taxon = "target_taxon_id"

    aliases = (
        aliases[[original, search_id]]
        .dropna()
        .drop_duplicates()
    )

    if aliases[original].duplicated().any():
        raise ValueError(
            "A target protein accession has multiple search IDs"
        )

    unexpected = set(hits[original]) - set(aliases[search_id])

    if unexpected:
        raise ValueError(
            f"Hits without a known search ID: "
            f"{sorted(unexpected)[:10]}"
        )

    # Original accession -> source taxon -> search identity.
    known = (
        taxon_map[[original, taxon]]
        .dropna(subset=[taxon])
        .drop_duplicates()
        .merge(
            aliases,
            on=original,
            how="inner",
            validate="m:1",
        )
        .assign(
            target_taxon_id=lambda x: x[taxon].astype("Int64")
        )
    )

    # Rank the representatives, not the original aliases.
    representative_taxa = (
        known[[search_id, taxon]]
        .drop_duplicates()
        .rename(columns={search_id: original})
    )

    ranked = rank_hits(
        hits,
        representative_taxa,
        max_hits=max_hits,
    )

    output_columns = [
        *ranked.columns,
        search_id,
    ]

    ranked = ranked.rename(
        columns={original: search_id}
    )

    # Restore original accession relationships only in
    # their appropriate source-taxonomic context.
    expanded_known = ranked.merge(
        known,
        on=[search_id, taxon],
        how="inner",
        validate="m:m",
    )

    # Preserve accessions with no known source taxon.
    # Their forward evidence is still meaningful, but
    # reverse evidence must not be borrowed from aliases.
    unknown_aliases = aliases.loc[
        ~aliases[original].isin(known[original])
    ]

    forward = ranked.drop_duplicates([
        search_id,
        "ortholog_uniprot_id",
    ])

    expanded_unknown = forward.merge(
        unknown_aliases,
        on=search_id,
        how="inner",
        validate="m:m",
    )

    expanded_unknown = expanded_unknown.assign(
        target_taxon_id=pd.Series(
            pd.NA,
            index=expanded_unknown.index,
            dtype="Int64",
        ),

        orthology_reverse_rank=pd.Series(
            pd.NA,
            index=expanded_unknown.index,
            dtype="Int64",
        ),

        orthology_reverse_relative_bit_score=float("nan"),

        orthology_reverse_rank_uncertain=pd.Series(
            pd.NA,
            index=expanded_unknown.index,
            dtype="boolean",
        ),

        orthology_is_restricted_rbh=lambda x: (
            x["orthology_is_best_forward_hit"]
            .astype("boolean")
            & pd.Series(
                pd.NA,
                index=x.index,
                dtype="boolean",
            )
        ),
    )

    # Preserve nullable semantics for any additional
    # sequential pseudo-RBH annotation, if implemented.
    if "orthology_is_pseudo_rbh" in expanded_unknown:

        expanded_unknown["orthology_is_pseudo_rbh"] = (
            expanded_unknown["orthology_is_best_forward_hit"]
            .astype("boolean")
            & pd.Series(
                pd.NA,
                index=expanded_unknown.index,
                dtype="boolean",
            )
        )

    expanded = pd.concat(
        [expanded_known, expanded_unknown],
        ignore_index=True,
    )

    keys = [
        original,
        taxon,
        "ortholog_uniprot_id",
    ]

    if expanded.duplicated(keys).any():
        raise ValueError(
            "Duplicated orthology rows after alias expansion"
        )

    return expanded[output_columns]


def annotate_coverage(ranked: pd.DataFrame) -> pd.DataFrame:

    return ranked.assign(
        orthology_geometric_coverage=lambda x: (
            x["orthology_target_coverage"]
            * x["orthology_ortholog_coverage"]
        ) ** 0.5,

        orthology_min_coverage=lambda x: x[[
            "orthology_target_coverage",
            "orthology_ortholog_coverage",
        ]].min(axis=1, skipna=False),

        orthology_length_ratio=lambda x: (
            x[[
                "target_protein_length",
                "ortholog_length",
            ]].min(axis=1, skipna=False)
            / x[[
                "target_protein_length",
                "ortholog_length",
            ]].max(axis=1, skipna=False)
        ),

        orthology_coverage_adjusted_identity=lambda x: (
            x["orthology_identity"]
            * x["orthology_geometric_coverage"]
        ),
    )


def annotate_afdb(
    ranked: pd.DataFrame,
    lookup: pd.DataFrame | None = None,
    target_mapping=None
):
    ranked = ranked.copy(deep=False)

    if lookup is None:
        target = pd.Series(
            pd.NA,
            index=ranked.index,
            dtype="string",
        )
        ortholog = target.copy()

    else:
        mapping = lookup.set_index("uniprot_id")["cluster_id"]
        if not mapping.index.is_unique:
            raise ValueError("Non-unique UniProt IDs in AFDB cluster lookup")
        
        target_ids = ranked["target_protein_uniprot_id"]
        if target_mapping is not None:
            target_ids = target_ids.map(target_mapping)

        target = (
            target_ids
            .map(mapping)
            .astype("string")
        )

        ortholog = (
            ranked["ortholog_uniprot_id"]
            .map(mapping)
            .astype("string")
        )

    ranked = ranked.assign(
        target_protein_afdb_cluster_id=target,
        ortholog_afdb_cluster_id=ortholog,
        orthology_afdb_same_cluster=lambda x: (
            x["target_protein_afdb_cluster_id"] == x["ortholog_afdb_cluster_id"]
        ),
    )

    return ranked


if __name__ == "__main__":

    import polars as pl

    HITS = sys.argv[1]
    TARGETS = sys.argv[2]
    PROTEINS = sys.argv[3]
    MAX_HITS = int(sys.argv[4])

    hit_types = {
        **dict.fromkeys([
            "target_protein_uniprot_id", "ortholog_uniprot_id",
            "target_protein_accession", "ortholog_accession",
        ], pl.String),
        **dict.fromkeys([
            "target_protein_length", "ortholog_length",
            "orthology_alignment_length", "orthology_gap_openings",
            "orthology_mismatches", "orthology_raw_score",
            "orthology_aln_target_start", "orthology_aln_target_end",
            "orthology_aln_ortholog_start", "orthology_aln_ortholog_end",
        ], pl.Int64),
        **dict.fromkeys([
            "orthology_identity", "orthology_e_value", "orthology_bit_score",
            "orthology_target_coverage", "orthology_ortholog_coverage",
        ], pl.Float64),
    }
    hits = pl.scan_csv(
        HITS, 
        separator="\t", 
        schema_overrides=hit_types,
    ).collect().to_pandas()
    print_err(f"[INFO] {hits.shape=}")

    targets = pl.scan_parquet(
        f"{TARGETS}/**/*.parquet", 
        hive_partitioning=True,
    ).select(["target_taxon_id", "target_chembl_id"]).unique()

    protein_table = pl.scan_parquet(
        f"{PROTEINS}/**/*.parquet", 
        hive_partitioning=True,
    )

    protein_columns = protein_table.collect_schema().names()

    proteins = protein_table.select([
        "target_chembl_id",
        "target_protein_uniprot_id",
    ]).unique()

    taxon_map = (
        targets
        .join(
            proteins,
            on="target_chembl_id",
            how="left",
            validate="1:m",
        )
        .collect()
        .to_pandas()
    )

    if "target_protein_search_id" in protein_columns:
        aliases = (
            protein_table
            .select([
                "target_protein_uniprot_id",
                "target_protein_search_id",
            ])
            .unique()
            .collect()
            .to_pandas()
        )

        ranked = rank_hits_with_aliases(
            hits,
            taxon_map,
            aliases,
            max_hits=MAX_HITS,
        )
    else:
        ranked = rank_hits(
            hits,
            taxon_map,
            max_hits=MAX_HITS,
        )

    ranked = annotate_coverage(ranked)
    
    lookup = None
    target_mapping = None

    if "target_protein_afdb_uniprot_id" in protein_columns:
        afdb_ids = (
            protein_table
            .select([
                "target_protein_uniprot_id",
                "target_protein_afdb_uniprot_id",
            ])
            .unique()
            .collect()
            .to_pandas()
            .dropna(subset=[
                "target_protein_uniprot_id"
            ])
            .set_index("target_protein_uniprot_id")
        )

        if not afdb_ids.index.is_unique:
            raise ValueError(
                "Conflicting target protein AFDB mappings"
            )

        target_mapping = afdb_ids["target_protein_afdb_uniprot_id"]

    if len(sys.argv) > 5:
        target_ids = ranked["target_protein_uniprot_id"]

        if target_mapping is not None:
            target_ids = target_ids.map(target_mapping)

        accessions = (
            pd.concat(
                [
                    target_ids,
                    ranked["ortholog_uniprot_id"],
                ],
                ignore_index=True,
            )
            .dropna()
            .unique()
            .tolist()
        )

        lookup = (
            pl.scan_csv(
                sys.argv[5],
                separator="\t",
            )
            .join(
                pl.DataFrame(
                    {"uniprot_id": accessions},
                    schema={"uniprot_id": pl.String},
                ).lazy(),
                on="uniprot_id",
                how="semi",
            )
            .collect()
            .to_pandas()
        )

    ranked = annotate_afdb(
        ranked,
        lookup,
        target_mapping=target_mapping,
    )
    print_err(
        "[INFO] AFDB cluster co-membership:\n"
        + str(
            ranked["orthology_afdb_same_cluster"]
            .value_counts(dropna=False)
        )
    )
    for column in [
        "target_protein_uniprot_id", "ortholog_uniprot_id",
        "target_protein_accession", "ortholog_accession",
        "target_protein_search_id",
    ]:
        if column in ranked:
            ranked[column] = ranked[column].astype("string")
    ranked.to_parquet(
        "ranked.parquet", 
        compression="zstd", 
        index=False,
    )

    print_err(f"[INFO] {ranked.shape=}")
    print_err(f"[INFO] {ranked['orthology_is_best_forward_hit'].sum()=} {ranked['orthology_is_restricted_rbh'].sum()=}")
