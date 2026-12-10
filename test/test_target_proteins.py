import polars as pl
import pytest

from conftest import load_module


@pytest.fixture
def tp():
    return load_module("target-proteins.py")


def test_accession_table(tp):

    proteins = pl.DataFrame({
        tp.A: [
            "P12345",
            "Q12345",
            "Q12345",
            "Q67890",
            "P67890",
        ],
        tp.S: [
            "ACDEFG",
            "ACDEFG",
            "ACDEFG",
            "ACDEFG",
            "ACDEFA",
        ],
        tp.T: ["9606"] * 5,
    })

    mappings = pl.DataFrame({
        tp.A: ["P12345", "Q12345", "Q67890", "P67890"],
        tp.C: ["P12345", "P12345", None, "P12345"],
        tp.CANDIDATES: ["P12345", "P12345", None, "P12345"],
        tp.STATUS: ["active", "merged", "deleted", "merged"],
        "_current_sequence": ["ACDEFG", "ACDEFG", None, "ACDEFG"],
        "_current_taxon_id": ["9606", "9606", None, "9606"],
        tp.RELEASE: ["fixture"] * 4,
    })

    result = tp.accession_table(proteins, mappings)

    assert result.height == 4
    assert result[tp.A].n_unique() == 4

    rows = {
        row[tp.A]: row
        for row in result.to_dicts()
    }

    # Verified aliases share a search ID.
    assert rows["P12345"][tp.Q] == "P12345"
    assert rows["Q12345"][tp.Q] == "P12345"

    # Deleted accessions remain searchable.
    assert rows["Q67890"][tp.Q] == "Q67890"
    assert rows["Q67890"][tp.C] is None

    # Sequence mismatch prevents alias collapse and AFDB transfer.
    assert rows["P67890"][tp.Q] == "P67890"
    assert rows["P67890"][tp.F] is None

    # The many-to-one join preserves ChEMBL record multiplicity.
    enriched = proteins.join(
        result,
        on=tp.A,
        how="left",
        validate="m:1",
    )

    assert enriched.height == proteins.height

    enriched = enriched.with_columns(
        pl.lit("CHEMBL_TEST").alias("target_chembl_id"),
        pl.int_range(pl.len()).alias("target_protein_component_id"),
    )

    fasta, manifest = tp.fasta_input(enriched)

    assert fasta.height == 3
    assert manifest.height == 5

    assert manifest["target_protein_in_search"].all()
