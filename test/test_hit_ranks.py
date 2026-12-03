"""Regression tests for the hit-rank annotation (`hit_ranks_py` in modules/snippets.nf).

The code under test is extracted verbatim from the Nextflow snippet, so these tests exercise
exactly what the pipeline runs. Run with: pytest test/test_hit_ranks.py
"""

import re
import textwrap
from pathlib import Path

import pandas as pd
import pytest

SNIPPETS = Path(__file__).resolve().parent.parent / "bin" / "py" / "rank-hits.py"


def make_hits(rows):
    """rows: (target, ortholog, score). bit_score is derived from, and rank-equivalent to, the raw score."""
    return pd.DataFrame(
        [
            {
                "target_uniprot_id": t,
                "ortholog_uniprot_id": o,
                "bit_score": s * 0.45,
                "raw_score": s,
            }
            for t, o, s in rows
        ]
    )


def make_taxa(mapping):
    return pd.DataFrame(
        [{"target_uniprot_id": t, "target_taxon_id": x} for t, x in mapping]
    )


def get(ranked, target, ortholog, taxon=None):
    mask = (ranked["target_uniprot_id"] == target) & (ranked["ortholog_uniprot_id"] == ortholog)
    if taxon is not None:
        mask &= ranked["target_taxon_id"] == taxon
    assert mask.sum() == 1, f"expected exactly one row for {target}-{ortholog}, got {mask.sum()}"
    return ranked[mask].iloc[0]


def rbh_pairs(ranked):
    flagged = ranked[ranked["is_restricted_rbh"].fillna(False).astype(bool)]
    return set(zip(flagged["target_uniprot_id"], flagged["ortholog_uniprot_id"]))


def test_sequential_filter_counterexample_only_b_y_is_reciprocal():
    hits = make_hits([("A", "X", 100), ("A", "Y", 80), ("B", "X", 110), ("B", "Y", 120)])
    ranked = rank_hits(hits, make_taxa([("A", 1), ("B", 1)]))
    assert rbh_pairs(ranked) == {("B", "Y")}
    ax = get(ranked, "A", "X")
    assert ax["is_best_hit"] and ax["forward_rank"] == 1 and ax["reverse_target_rank"] == 2
    assert not ax["is_restricted_rbh"]
    assert get(ranked, "A", "Y")["forward_relative_bit_score"] == pytest.approx(0.8)
    assert get(ranked, "A", "X")["reverse_relative_bit_score"] == pytest.approx(100 / 110)


def test_ties_are_all_retained():
    ranked = rank_hits(make_hits([("C", "Z", 50), ("D", "Z", 50)]), make_taxa([("C", 1), ("D", 1)]))
    assert rbh_pairs(ranked) == {("C", "Z"), ("D", "Z")}
    assert (ranked["reverse_target_rank"] == 1).all()


def test_ranks_use_raw_score_so_rounded_bit_scores_do_not_break_ties():
    hits = make_hits([("C", "Z", 50), ("D", "Z", 50)])
    hits["bit_score"] = [22.5, 22.4]  # same raw score, rounding differs
    ranked = rank_hits(hits, make_taxa([("C", 1), ("D", 1)]))
    assert rbh_pairs(ranked) == {("C", "Z"), ("D", "Z")}


def test_rounded_bit_scores_do_not_create_ties_when_raw_scores_differ():
    # Different raw scores whose bit scores round to the same value: D-Z is strictly better than C-Z
    hits = make_hits([("C", "Z", 100), ("D", "Z", 101)])
    hits["bit_score"] = [45.0, 45.0]
    ranked = rank_hits(hits, make_taxa([("C", 1), ("D", 1)]))
    assert rbh_pairs(ranked) == {("D", "Z")}
    assert get(ranked, "C", "Z")["reverse_target_rank"] == 2


def test_reverse_ranks_are_independent_across_source_species():
    hits = make_hits([("A", "X", 100), ("B", "X", 110), ("E", "X", 200)])
    ranked = rank_hits(hits, make_taxa([("A", 1), ("B", 1), ("E", 2)]))
    assert get(ranked, "E", "X")["is_restricted_rbh"]  # best in its own species...
    assert get(ranked, "B", "X")["reverse_target_rank"] == 1  # ...and does not demote species 1
    assert get(ranked, "A", "X")["reverse_target_rank"] == 2


def test_several_chembl_records_per_protein_do_not_duplicate_hits():
    hits = make_hits([("A", "X", 100), ("B", "X", 90)])
    taxa = pd.DataFrame(
        {
            "target_uniprot_id": ["A", "A", "B"],
            "target_taxon_id": [1, 1, 1],
            "target_chembl_id": ["CHEMBL1", "CHEMBL2", "CHEMBL3"],
        }
    )
    ranked = rank_hits(hits, taxa)
    assert len(ranked) == 2
    assert not ranked.duplicated(["target_uniprot_id", "ortholog_uniprot_id", "target_taxon_id"]).any()
    assert get(ranked, "B", "X")["reverse_target_rank"] == 2  # not inflated by A's two records


def test_repeated_protein_pairs_keep_the_best_alignment():
    messages = []
    hits = make_hits([("A", "X", 60), ("A", "X", 100), ("B", "X", 80)])
    ranked = rank_hits(hits, make_taxa([("A", 1), ("B", 1)]), log=messages.append)
    assert len(ranked) == 2
    assert get(ranked, "A", "X")["raw_score"] == 100
    assert any("repeated protein pairs" in m for m in messages)


def test_conflicting_taxonomy_keeps_every_mapping_and_is_ranked_per_taxon():
    hits = make_hits([("A", "X", 100), ("B", "X", 110), ("C", "X", 90)])
    taxa = make_taxa([("A", 1), ("A", 2), ("B", 1), ("C", 2)])
    ranked = rank_hits(hits, taxa)
    assert len(ranked) == 4  # A appears once per taxon
    a1, a2 = get(ranked, "A", "X", 1), get(ranked, "A", "X", 2)
    assert a1["forward_rank"] == a2["forward_rank"] == 1  # forward rank is protein-level
    assert a1["reverse_target_rank"] == 2  # B (110) beats A within taxon 1
    assert a2["reverse_target_rank"] == 1  # A (100) beats C (90) within taxon 2
    assert a2["is_restricted_rbh"] and not a1["is_restricted_rbh"]


def test_missing_taxonomy_gives_undefined_reverse_ranks():
    hits = make_hits([("F", "X", 100), ("F", "Y", 50), ("A", "X", 90)])
    ranked = rank_hits(hits, make_taxa([("A", 1)]))  # F has no taxon
    best = get(ranked, "F", "X")
    other = get(ranked, "F", "Y")
    for column in ["reverse_target_rank", "reverse_relative_bit_score", "reverse_rank_uncertain"]:
        assert pd.isna(best[column]), column
    assert best["forward_rank"] == 1 and best["is_best_hit"]
    assert pd.isna(best["is_restricted_rbh"])  # unknown, not failed
    assert other["is_restricted_rbh"] is False or other["is_restricted_rbh"] == False  # noqa: E712
    assert not pd.isna(other["is_restricted_rbh"])  # not the best hit, so definitely not an RBH
    assert get(ranked, "A", "X")["reverse_target_rank"] == 1  # unaffected by F's unknown taxon


def test_empty_hit_table_gives_valid_output_with_full_schema():
    columns = ["target_uniprot_id", "ortholog_uniprot_id", "bit_score", "raw_score"]
    ranked = rank_hits(pd.DataFrame(columns=columns), make_taxa([("A", 1)]))
    assert len(ranked) == 0
    assert list(ranked.columns) == columns + RANK_COLUMNS


def test_output_keeps_input_columns_first_and_all_hits():
    hits = make_hits([("A", "X", 100), ("A", "Y", 80), ("B", "X", 110)])
    hits["target_ortholog_coverage"] = 0.5
    ranked = rank_hits(hits, make_taxa([("A", 1), ("B", 1)]))
    assert list(ranked.columns) == list(hits.columns) + RANK_COLUMNS
    assert len(ranked) == len(hits)  # nothing filtered


def test_hit_limit_reached_flags_targets_and_uncertain_reverse_ranks():
    # B reached the limit (2 hits) without reporting X; its weakest reported score is 250.
    # An unreported B-X alignment could therefore score up to 250.
    hits = make_hits(
        [
            ("B", "Y", 300), ("B", "W", 250),   # B: limit reached
            ("A", "X", 100),                     # A-X: 100 <= 250, so its reverse rank is uncertain
            ("A", "V", 400),                     # A-V: 400 > 250, so it is safe even though B is capped
        ]
    )
    ranked = rank_hits(hits, make_taxa([("A", 1), ("B", 1)]), max_hits=2)
    assert get(ranked, "B", "Y")["forward_hit_limit_reached"]
    assert get(ranked, "A", "X")["forward_hit_limit_reached"]  # A has 2 hits as well
    assert get(ranked, "A", "X")["reverse_rank_uncertain"]
    assert not get(ranked, "A", "V")["reverse_rank_uncertain"]
    # A's own flag is set here only because it also has 2 hits: check a target below the limit
    hits = make_hits([("B", "Y", 300), ("B", "W", 250), ("A", "X", 100)])
    ranked = rank_hits(hits, make_taxa([("A", 1), ("B", 1)]), max_hits=2)
    ax = get(ranked, "A", "X")
    assert not ax["forward_hit_limit_reached"]  # A is complete...
    assert ax["reverse_rank_uncertain"]  # ...but its reverse rank still depends on B's hidden hits


def test_capped_target_in_another_species_does_not_make_ranks_uncertain():
    hits = make_hits([("B", "Y", 300), ("B", "W", 250), ("A", "X", 100)])
    ranked = rank_hits(hits, make_taxa([("A", 1), ("B", 2)]), max_hits=2)
    assert not get(ranked, "A", "X")["reverse_rank_uncertain"]


def test_uncapped_search_has_no_limit_flags():
    hits = make_hits([("B", "Y", 300), ("B", "W", 250), ("A", "X", 100)])
    ranked = rank_hits(hits, make_taxa([("A", 1), ("B", 1)]), max_hits=0)
    assert not ranked["forward_hit_limit_reached"].any()
    assert not ranked["reverse_rank_uncertain"].any()
