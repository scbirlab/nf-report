#!/usr/bin/env python

import sys

from carabiner import print_err
import pandas as pd

PAIR_COLUMNS = ["target_uniprot_id", "ortholog_uniprot_id"]
RANK_COLUMNS = [
    "target_taxon_id",
    "forward_rank",
    "reverse_target_rank",
    "forward_relative_bit_score",
    "reverse_relative_bit_score",
    "n_forward_hits",
    "forward_hit_limit_reached",
    "reverse_rank_uncertain",
    "is_best_hit",
    "is_restricted_rbh",
]


def _reverse_rank_uncertain(ranked: pd.DataFrame, score: str):
    # A hit (t, o) has an uncertain reverse rank when some target t2 from the same source
    # species reached the hit limit without reporting o, and the weakest score t2 did report
    # is not below the score of (t, o): the unreported alignment of t2 to o might then
    # outrank or tie it. Targets that did not reach the limit are complete.
    uncertain = pd.Series(False, index=ranked.index, dtype="boolean")
    uncertain[ranked["target_taxon_id"].isna()] = pd.NA
    capped = ranked.loc[ranked["forward_hit_limit_reached"].fillna(False).astype(bool)]
    if capped.empty:
        return uncertain
    weakest = (
        capped
        .groupby(["target_taxon_id", "target_uniprot_id"])[score]
        .min()
        .reset_index()
        .sort_values(score, ascending=False)
    )
    for taxon, caps in weakest.groupby("target_taxon_id"):
        cap_targets = caps["target_uniprot_id"].tolist()
        cap_scores = caps[score].tolist()
        in_taxon = ranked.loc[(ranked["target_taxon_id"] == taxon).fillna(False).astype(bool)]
        for _, group in in_taxon.groupby("ortholog_uniprot_id"):
            reporting = set(group["target_uniprot_id"])
            ceiling = next(
                (s for t, s in zip(cap_targets, cap_scores) if t not in reporting),
                None,
            )
            if ceiling is not None:
                uncertain.loc[group.index] = (group[score] <= ceiling).to_numpy()
    return uncertain


def rank_hits(
    hits: pd.DataFrame,
    taxon_map, 
    max_hits: int = 0
):
    # hits: DIAMOND hit table (one row per target-ortholog pair expected)

    # taxon_map: target_uniprot_id -> target_taxon_id (may repeat, may have gaps)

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
    score = "raw_score" if "raw_score" in hits.columns else "bit_score"

    hits = hits.assign(**{
        col: lambda x, c=col: pd.to_numeric(x[c])
        for col in {score, "bit_score"}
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
    forward = hits.groupby("target_uniprot_id")
    hits = (
        hits
        .assign(
            forward_rank=forward[score].rank(method="min", ascending=False).astype(int),
            forward_relative_bit_score=hits["bit_score"] / forward["bit_score"].transform("max"),
            n_forward_hits=forward[score].transform("size").astype(int),
            forward_hit_limit_reached=lambda x: (max_hits > 0) & (x["n_forward_hits"] >= max_hits),
        )
    )

    # Keep every distinct (accession, taxon) mapping rather than choosing one
    taxon_map = (
        taxon_map[["target_uniprot_id", "target_taxon_id"]]
        .dropna(subset=["target_taxon_id"])
        .drop_duplicates()
        .assign(target_taxon_id=lambda x: x["target_taxon_id"].astype(int))
    )

    n_taxa = taxon_map.groupby("target_uniprot_id")["target_taxon_id"].nunique()
    n_dupes = int((n_taxa > 1).sum())
    if n_dupes > 0:
        print_err(f"NOTE: {n_dupes} target accessions map to several taxa; keeping every mapping")
    
    ranked = (
        hits
        .merge(
            taxon_map, 
            on="target_uniprot_id", 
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
            reverse_target_rank=reverse[score].rank(method="min", ascending=False).astype("Int64"),
            reverse_relative_bit_score=ranked["bit_score"] / reverse["bit_score"].transform("max"),
            reverse_rank_uncertain=_reverse_rank_uncertain(ranked, score),
            is_best_hit=(ranked["forward_rank"] == 1).astype(bool),
            # nullable: NA when this is a best hit whose reverse rank is unknown (no taxon)
            is_restricted_rbh=lambda x: x["is_best_hit"].astype("boolean") & (x["reverse_target_rank"] == 1),
        )
    )
    return ranked[original_columns + RANK_COLUMNS]


if __name__ == "__main__": 

    HITS = sys.argv[1]
    TARGETS = sys.argv[2]
    MAX_HITS = int(sys.argv[3])

    hits = pd.read_csv(HITS, sep="\t")
    targets = pd.read_csv(
        TARGETS, 
        sep="\t", 
        usecols=["target_uniprot_id", "target_taxon_id"],
    )
    print_err(f"{hits.shape=}")

    ranked = rank_hits(
        hits, 
        targets,
        max_hits=int(MAX_HITS),  # 0 = uncapped
    )
    ranked.to_csv("hits-ranked.tsv.gz", sep="\t", index=False)

    print_err(f"{ranked.shape=}")
    print_err(f"{ranked['is_best_hit'].sum()=} {ranked['is_restricted_rbh'].sum()=}")
