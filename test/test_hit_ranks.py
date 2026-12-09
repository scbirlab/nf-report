"""Unit tests for bin/py/rank-hits.py (hit rank annotation), imported directly.

Run with: pytest test/test_hit_ranks.py
"""

import subprocess
import sys

import pandas as pd
import pytest

from conftest import BIN_PY


def write_target_tables(path, mapping):
    targets = pd.DataFrame(
        [
            {
                "target_chembl_id": f"CHEMBL{i}",
                "target_taxon_id": taxon,
            }
            for i, (_, taxon) in enumerate(mapping)
        ]
    )

    proteins = pd.DataFrame(
        [
            {
                "target_chembl_id": f"CHEMBL{i}",
                "target_protein_uniprot_id": accession,
            }
            for i, (accession, _) in enumerate(mapping)
        ]
    )

    targets.to_csv(
        path / "targets.tsv.gz",
        sep="\t",
        index=False,
    )

    proteins.to_csv(
        path / "proteins.tsv.gz",
        sep="\t",
        index=False,
    )


@pytest.fixture
def rank_hits(rank_hits_module):
    return rank_hits_module.rank_hits


@pytest.fixture
def rank_columns(rank_hits_module):
    return rank_hits_module.RANK_COLUMNS


def make_hits(rows):
    """Synthetic DIAMOND hits with deterministic alignment metrics.

    rows: (target, ortholog, raw_score)
    """

    return pd.DataFrame(
        [
            {
                "target_protein_uniprot_id": t,
                "ortholog_uniprot_id": o,
                "orthology_bit_score": s * 0.45,
                "orthology_raw_score": s,
            }
            for t, o, s in rows
        ],
        columns=[
            "target_protein_uniprot_id",
            "ortholog_uniprot_id",
            "orthology_bit_score",
            "orthology_raw_score",
        ],
    ).assign(
        target_protein_length=200,
        ortholog_length=400,
        orthology_alignment_length=160,
        orthology_target_coverage=0.8,
        orthology_ortholog_coverage=0.4,
        orthology_identity=0.6,
    )


def make_taxa(mapping):
    return pd.DataFrame(
        [{"target_protein_uniprot_id": t, "target_taxon_id": x} for t, x in mapping]
    )


def get(ranked, target, ortholog, taxon=None):
    mask = (ranked["target_protein_uniprot_id"] == target) & (ranked["ortholog_uniprot_id"] == ortholog)
    if taxon is not None:
        mask &= ranked["target_taxon_id"] == taxon
    assert mask.sum() == 1, f"expected exactly one row for {target}-{ortholog}, got {mask.sum()}"
    return ranked[mask].iloc[0]


def rbh_pairs(ranked):
    flagged = ranked[ranked["orthology_is_restricted_rbh"].fillna(False).astype(bool)]
    return set(zip(flagged["target_protein_uniprot_id"], flagged["ortholog_uniprot_id"]))


def test_sequential_filter_counterexample_only_b_y_is_reciprocal(rank_hits):
    hits = make_hits([("A", "X", 100), ("A", "Y", 80), ("B", "X", 110), ("B", "Y", 120)])
    ranked = rank_hits(hits, make_taxa([("A", 1), ("B", 1)]))
    assert rbh_pairs(ranked) == {("B", "Y")}
    ax = get(ranked, "A", "X")
    assert ax["orthology_is_best_forward_hit"] and ax["orthology_forward_rank"] == 1 and ax["orthology_reverse_rank"] == 2
    assert not ax["orthology_is_restricted_rbh"]
    assert get(ranked, "A", "Y")["orthology_forward_relative_bit_score"] == pytest.approx(0.8)
    assert get(ranked, "A", "X")["orthology_reverse_relative_bit_score"] == pytest.approx(100 / 110)


def test_ties_are_all_retained(rank_hits):
    ranked = rank_hits(make_hits([("C", "Z", 50), ("D", "Z", 50)]), make_taxa([("C", 1), ("D", 1)]))
    assert rbh_pairs(ranked) == {("C", "Z"), ("D", "Z")}
    assert (ranked["orthology_reverse_rank"] == 1).all()


def test_ranks_use_raw_score_so_rounded_bit_scores_do_not_break_ties(rank_hits):
    hits = make_hits([("C", "Z", 50), ("D", "Z", 50)])
    hits["orthology_bit_score"] = [22.5, 22.4]  # same raw score, rounding differs
    ranked = rank_hits(hits, make_taxa([("C", 1), ("D", 1)]))
    assert rbh_pairs(ranked) == {("C", "Z"), ("D", "Z")}


def test_rounded_bit_scores_do_not_create_ties_when_raw_scores_differ(rank_hits):
    # Different raw scores whose bit scores round to the same value: D-Z is strictly better than C-Z
    hits = make_hits([("C", "Z", 100), ("D", "Z", 101)])
    hits["orthology_bit_score"] = [45.0, 45.0]
    ranked = rank_hits(hits, make_taxa([("C", 1), ("D", 1)]))
    assert rbh_pairs(ranked) == {("D", "Z")}
    assert get(ranked, "C", "Z")["orthology_reverse_rank"] == 2


def test_reverse_ranks_are_independent_across_source_species(rank_hits):
    hits = make_hits([("A", "X", 100), ("B", "X", 110), ("E", "X", 200)])
    ranked = rank_hits(hits, make_taxa([("A", 1), ("B", 1), ("E", 2)]))
    assert get(ranked, "E", "X")["orthology_is_restricted_rbh"]  # best in its own species...
    assert get(ranked, "B", "X")["orthology_reverse_rank"] == 1  # ...and does not demote species 1
    assert get(ranked, "A", "X")["orthology_reverse_rank"] == 2


def test_several_chembl_records_per_protein_do_not_duplicate_hits(rank_hits):
    hits = make_hits([("A", "X", 100), ("B", "X", 90)])
    taxa = pd.DataFrame(
        {
            "target_protein_uniprot_id": ["A", "A", "B"],
            "target_taxon_id": [1, 1, 1],
            "target_chembl_id": ["CHEMBL1", "CHEMBL2", "CHEMBL3"],
        }
    )
    ranked = rank_hits(hits, taxa)
    assert len(ranked) == 2
    assert not ranked.duplicated(["target_protein_uniprot_id", "ortholog_uniprot_id", "target_taxon_id"]).any()
    assert get(ranked, "B", "X")["orthology_reverse_rank"] == 2  # not inflated by A's two records


def test_repeated_protein_pairs_keep_the_best_alignment(rank_hits, capsys):
    hits = make_hits([("A", "X", 60), ("A", "X", 100), ("B", "X", 80)])
    ranked = rank_hits(hits, make_taxa([("A", 1), ("B", 1)]))
    assert len(ranked) == 2
    assert get(ranked, "A", "X")["orthology_raw_score"] == 100
    assert "repeated protein pairs" in capsys.readouterr().err


def test_conflicting_taxonomy_keeps_every_mapping_and_is_ranked_per_taxon(rank_hits):
    hits = make_hits([("A", "X", 100), ("B", "X", 110), ("C", "X", 90)])
    taxa = make_taxa([("A", 1), ("A", 2), ("B", 1), ("C", 2)])
    ranked = rank_hits(hits, taxa)
    assert len(ranked) == 4  # A appears once per taxon
    a1, a2 = get(ranked, "A", "X", 1), get(ranked, "A", "X", 2)
    assert a1["orthology_forward_rank"] == a2["orthology_forward_rank"] == 1  # forward rank is protein-level
    assert a1["orthology_reverse_rank"] == 2  # B (110) beats A within taxon 1
    assert a2["orthology_reverse_rank"] == 1  # A (100) beats C (90) within taxon 2
    assert a2["orthology_is_restricted_rbh"] and not a1["orthology_is_restricted_rbh"]


def test_missing_taxonomy_gives_undefined_reverse_ranks(rank_hits):
    hits = make_hits([("F", "X", 100), ("F", "Y", 50), ("A", "X", 90)])
    ranked = rank_hits(hits, make_taxa([("A", 1)]))  # F has no taxon
    best = get(ranked, "F", "X")
    other = get(ranked, "F", "Y")
    for column in ["orthology_reverse_rank", "orthology_reverse_relative_bit_score", "orthology_reverse_rank_uncertain"]:
        assert pd.isna(best[column]), column
    assert best["orthology_forward_rank"] == 1 and best["orthology_is_best_forward_hit"]
    assert pd.isna(best["orthology_is_restricted_rbh"])  # unknown, not failed
    assert other["orthology_is_restricted_rbh"] is False or other["orthology_is_restricted_rbh"] == False  # noqa: E712
    assert not pd.isna(other["orthology_is_restricted_rbh"])  # not the best hit, so definitely not an RBH
    assert get(ranked, "A", "X")["orthology_reverse_rank"] == 1  # unaffected by F's unknown taxon


def test_empty_hit_table_gives_valid_output_with_full_schema(rank_hits, rank_columns):
    columns = ["target_protein_uniprot_id", "ortholog_uniprot_id", "orthology_bit_score", "orthology_raw_score"]
    ranked = rank_hits(pd.DataFrame(columns=columns), make_taxa([("A", 1)]))
    assert len(ranked) == 0
    assert list(ranked.columns) == columns + rank_columns


def test_output_keeps_input_columns_first_and_all_hits(rank_hits, rank_columns):
    hits = make_hits([("A", "X", 100), ("A", "Y", 80), ("B", "X", 110)])
    hits["orthology_target_coverage"] = 0.5
    ranked = rank_hits(hits, make_taxa([("A", 1), ("B", 1)]))
    assert list(ranked.columns) == list(hits.columns) + rank_columns
    assert len(ranked) == len(hits)  # nothing filtered


def test_hit_limit_reached_flags_targets_and_uncertain_reverse_ranks(rank_hits):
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
    assert get(ranked, "B", "Y")["orthology_forward_hit_limit_reached"]
    assert get(ranked, "A", "X")["orthology_forward_hit_limit_reached"]  # A has 2 hits as well
    assert get(ranked, "A", "X")["orthology_reverse_rank_uncertain"]
    assert not get(ranked, "A", "V")["orthology_reverse_rank_uncertain"]
    # A's own flag is set here only because it also has 2 hits: check a target below the limit
    hits = make_hits([("B", "Y", 300), ("B", "W", 250), ("A", "X", 100)])
    ranked = rank_hits(hits, make_taxa([("A", 1), ("B", 1)]), max_hits=2)
    ax = get(ranked, "A", "X")
    assert not ax["orthology_forward_hit_limit_reached"]  # A is complete...
    assert ax["orthology_reverse_rank_uncertain"]  # ...but its reverse rank still depends on B's hidden hits


def test_capped_target_in_another_species_does_not_make_ranks_uncertain(rank_hits):
    hits = make_hits([("B", "Y", 300), ("B", "W", 250), ("A", "X", 100)])
    ranked = rank_hits(hits, make_taxa([("A", 1), ("B", 2)]), max_hits=2)
    assert not get(ranked, "A", "X")["orthology_reverse_rank_uncertain"]


def test_uncapped_search_has_no_limit_flags(rank_hits):
    hits = make_hits([("B", "Y", 300), ("B", "W", 250), ("A", "X", 100)])
    ranked = rank_hits(hits, make_taxa([("A", 1), ("B", 1)]), max_hits=0)
    assert not ranked["orthology_forward_hit_limit_reached"].any()
    assert not ranked["orthology_reverse_rank_uncertain"].any()


def test_command_line_entry_point_writes_ranked_table(
    tmp_path,
    rank_columns,
    rank_hits_module,
):
    # the way Nextflow calls it: rank-hits.py <hits> <targets> <max_hits>, output in the working directory
    hits = make_hits([("A", "X", 100), ("A", "Y", 80), ("B", "X", 110)])
    hits_path = tmp_path / "hits.tsv.gz"
    targets_path = tmp_path / "targets.tsv.gz"
    proteins_path = tmp_path / "proteins.tsv.gz"
    hits.to_csv(hits_path, sep="\t", index=False)
    # the real ChEMBL target table has many other columns, and repeated accessions
    pd.DataFrame({
        "target_chembl_id": ["CHEMBL1", "CHEMBL2", "CHEMBL3"],
        "target_taxon_id": [1, 1, 1],
    }).to_csv(
        tmp_path / "targets.tsv.gz",
        sep="\t",
        index=False,
    )

    pd.DataFrame({
        "target_chembl_id": ["CHEMBL1", "CHEMBL2", "CHEMBL3"],
        "target_protein_uniprot_id": ["A", "A", "B"],
    }).to_csv(
        tmp_path / "proteins.tsv.gz",
        sep="\t",
        index=False,
    )
    run = subprocess.run(
        [
            sys.executable,
            str(BIN_PY / "rank-hits.py"),
            str(hits_path),
            str(targets_path),
            str(proteins_path),
            "0",
        ],
        cwd=tmp_path,
        capture_output=True,
        text=True,
    )
    assert run.returncode == 0, run.stderr
    ranked = pd.read_csv(
        tmp_path / "orthology.tsv.gz",
        sep="\t",
    )
    assert list(ranked.columns) == (
        list(hits.columns)
        + rank_columns
        + rank_hits_module.COVERAGE_COLUMNS
        + rank_hits_module.AFDB_COLUMNS
    )

    assert ranked[rank_hits_module.AFDB_COLUMNS].isna().all().all()
    assert rbh_pairs(ranked) == {("B", "X")}
    assert "ranked.shape" in run.stderr


def test_command_line_untaxed_target_leaves_empty_taxon_and_rbh(tmp_path):
    hits = make_hits([("F", "X", 100), ("A", "X", 90)])
    hits.to_csv(tmp_path / "hits.tsv.gz", sep="\t", index=False)
    write_target_tables(tmp_path, [("A", 1)])
    run = subprocess.run(
        [sys.executable, str(BIN_PY / "rank-hits.py"), "hits.tsv.gz", "targets.tsv.gz", "proteins.tsv.gz", "0"],
        cwd=tmp_path, capture_output=True, text=True,
    )
    assert run.returncode == 0, run.stderr
    assert "no taxon" in run.stderr
    ranked = pd.read_csv(
        tmp_path / "orthology.tsv.gz",
        sep="\t",
    )
    untaxed = ranked[ranked["target_protein_uniprot_id"] == "F"].iloc[0]
    assert pd.isna(untaxed["target_taxon_id"]) and pd.isna(untaxed["orthology_is_restricted_rbh"])


def test_max_hits_argument_reaches_the_limit_flags(tmp_path):
    hits = make_hits([("B", "Y", 300), ("B", "W", 250), ("A", "X", 100)])
    hits.to_csv(tmp_path / "hits.tsv.gz", sep="\t", index=False)
    write_target_tables(tmp_path, [("A", 1)])
    run = subprocess.run(
        [sys.executable, str(BIN_PY / "rank-hits.py"), "hits.tsv.gz", "targets.tsv.gz", "proteins.tsv.gz", "2"],
        cwd=tmp_path, capture_output=True, text=True,
    )
    assert run.returncode == 0, run.stderr
    ranked = pd.read_csv(
        tmp_path / "orthology.tsv.gz",
        sep="\t",
    )
    assert ranked.set_index("target_protein_uniprot_id").loc["B", "orthology_forward_hit_limit_reached"].all()
    assert not ranked.set_index("target_protein_uniprot_id").loc["A", "orthology_forward_hit_limit_reached"]


def test_afdb_cluster_annotation(rank_hits_module):
    hits = make_hits([
        ("A", "X", 100),
        ("A", "Y", 80),
        ("A", "Z", 60),
        ("B", "X", 40),
        ("C", "W", 20),
    ])

    lookup = pd.DataFrame({
        "uniprot_id": ["A", "X", "Y"],
        "cluster_id": ["R1", "R1", "R2"],
    })

    annotated = rank_hits_module.annotate_afdb(
        hits, lookup
    )

    same = annotated["orthology_afdb_same_cluster"]

    assert same.iloc[0] == True
    assert same.iloc[1] == False
    assert same.iloc[2:].isna().all()

    assert pd.api.types.is_bool_dtype(same.dtype)
    assert len(annotated) == len(hits)

    pd.testing.assert_frame_equal(
        annotated[hits.columns],
        hits,
    )


def test_afdb_annotation_disabled(rank_hits_module):
    hits = make_hits([("A", "X", 100)])

    annotated = rank_hits_module.annotate_afdb(hits)

    columns = [
        "target_protein_afdb_cluster_id",
        "ortholog_afdb_cluster_id",
        "orthology_afdb_same_cluster",
    ]

    assert annotated[columns].isna().all().all()
    assert len(annotated) == len(hits)


def test_afdb_conflicting_memberships(rank_hits_module):
    hits = make_hits([("A", "X", 100)])

    lookup = pd.DataFrame({
        "uniprot_id": ["A", "A"],
        "cluster_id": ["R1", "R2"],
    })

    with pytest.raises(ValueError):
        rank_hits_module.annotate_afdb(hits, lookup)


def test_coverage_annotation(rank_hits_module):

    hits = make_hits([("A", "X", 100)])

    annotated = rank_hits_module.annotate_coverage(hits)

    row = annotated.iloc[0]

    assert row["orthology_geometric_coverage"] == pytest.approx(
        (0.8 * 0.4) ** 0.5
    )

    assert row["orthology_min_coverage"] == pytest.approx(0.4)

    assert row["orthology_length_ratio"] == pytest.approx(0.5)

    assert row["orthology_coverage_adjusted_identity"] == pytest.approx(
        0.6 * (0.8 * 0.4) ** 0.5
    )

    assert list(annotated.columns) == (
        list(hits.columns)
        + rank_hits_module.COVERAGE_COLUMNS
    )

    pd.testing.assert_frame_equal(
        annotated[hits.columns],
        hits,
    )


def test_coverage_annotation_preserves_missing_values(rank_hits_module):

    hits = make_hits([("A", "X", 100)]).assign(
        orthology_ortholog_coverage=float("nan"),
    )

    annotated = rank_hits_module.annotate_coverage(hits)

    assert annotated[[
        "orthology_geometric_coverage",
        "orthology_min_coverage",
        "orthology_coverage_adjusted_identity",
    ]].isna().all().all()

    # Length ratio does not depend on alignment coverage.
    assert annotated["orthology_length_ratio"].iloc[0] == pytest.approx(
        0.5
    )


def test_empty_coverage_annotation(rank_hits_module):

    hits = make_hits([])

    annotated = rank_hits_module.annotate_coverage(hits)

    assert annotated.empty

    assert list(annotated.columns) == (
        list(hits.columns)
        + rank_hits_module.COVERAGE_COLUMNS
    )
