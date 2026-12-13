import importlib.util
from pathlib import Path

import pandas as pd


SCRIPT = (
    Path(__file__).resolve().parents[1]
    / "bin"
    / "py"
    / "rank-hits.py"
)

spec = importlib.util.spec_from_file_location(
    "rank_hits",
    SCRIPT,
)

mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)


def test_pseudo_rbh_differs_from_restricted_rbh():

    hits = pd.DataFrame({
        "target_protein_uniprot_id": ["A", "A", "B", "B"],
        "ortholog_uniprot_id": ["X", "Y", "X", "Y"],
        "orthology_bit_score": [100., 80., 110., 120.],
    })

    taxa = pd.DataFrame({
        "target_protein_uniprot_id": ["A", "B"],
        "target_taxon_id": [9606, 9606],
    })

    ranked = mod.rank_hits(hits, taxa)

    keys = [
        "target_protein_uniprot_id",
        "ortholog_uniprot_id",
    ]

    pseudo = set(
        ranked.loc[
            ranked.orthology_is_pseudo_rbh.fillna(False),
            keys,
        ].itertuples(index=False, name=None)
    )

    restricted = set(
        ranked.loc[
            ranked.orthology_is_restricted_rbh.fillna(False),
            keys,
        ].itertuples(index=False, name=None)
    )

    assert pseudo == {("A", "X"), ("B", "Y")}
    assert restricted == {("B", "Y")}


def test_pseudo_rbh_prefers_raw_score():

    hits = pd.DataFrame({
        "target_protein_uniprot_id": ["A", "A"],
        "ortholog_uniprot_id": ["X", "Y"],
        "orthology_bit_score": [100., 100.],
        "orthology_raw_score": [201, 200],
        "target_taxon_id": [9606, 9606],
    })

    assert mod.annotate_pseudo_rbh(hits).tolist() == [
        True, False,
    ]


def test_pseudo_rbh_ties_are_deterministic():

    hits = pd.DataFrame({
        "target_protein_uniprot_id": ["A", "A"],
        "ortholog_uniprot_id": ["X", "Y"],
        "orthology_bit_score": [100., 100.],
        "target_taxon_id": [9606, 9606],
    })

    for seed in range(5):

        shuffled = hits.sample(
            frac=1,
            random_state=seed,
        )

        selected = mod.annotate_pseudo_rbh(shuffled)

        assert (
            shuffled.loc[selected, "ortholog_uniprot_id"]
            .tolist()
            == ["Y"]
        )


def test_pseudo_rbh_preserves_source_taxon():

    hits = pd.DataFrame({
        "target_protein_uniprot_id": ["A", "B", "A"],
        "ortholog_uniprot_id": ["X", "X", "X"],
        "orthology_bit_score": [100., 120., 100.],
        "target_taxon_id": [9606, 9606, 10090],
    })

    assert mod.annotate_pseudo_rbh(hits).tolist() == [
        False,
        True,
        True,
    ]


def test_unknown_taxon_is_not_false():

    hits = pd.DataFrame({
        "target_protein_uniprot_id": ["A"],
        "ortholog_uniprot_id": ["X"],
        "orthology_bit_score": [100.],
        "target_taxon_id": [None],
    })

    assert mod.annotate_pseudo_rbh(hits).isna().all()