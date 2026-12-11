import importlib.util
from pathlib import Path

import pytest
import yaml


ROOT = Path(__file__).resolve().parents[1]

SCRIPT = ROOT / "bin" / "py" / "compile-metapaths.py"

loader = importlib.util.spec_from_file_location(
    "compile_metapaths",
    SCRIPT,
)

compiler = importlib.util.module_from_spec(loader)
loader.loader.exec_module(compiler)


@pytest.fixture
def specification():

    spec = yaml.safe_load(
        (ROOT / "assets" / "metapaths.yaml").read_text()
    )

    spec["metapath"]["sources"] = [
        "molecule",
        "target",
        "target_protein",
    ]

    spec["metapath"]["sinks"] = [
        "ortholog",
    ]

    return spec


def test_deterministic_compilation(specification):

    assert (
        compiler.compile_spec(specification)
        == compiler.compile_spec(specification)
    )


def test_source_sink_expansion(specification):

    plan = compiler.compile_spec(specification)

    tables = {
        output["table"]
        for output in plan["outputs"]
    }

    assert tables == {
        "molecule_parent_to_ortholog",
        "molecule_parent_to_ortholog_taxon",
        "molecule_to_ortholog",
        "molecule_to_ortholog_taxon",
        "target_to_ortholog",
        "target_to_ortholog_taxon",
        "target_protein_to_ortholog",
        "target_protein_to_ortholog_taxon",
    }


def test_implicit_sources_and_sinks(specification):

    specification["metapath"]["sources"] = []
    specification["metapath"]["sinks"] = []

    plan = compiler.compile_spec(specification)

    assert plan["sources"] == ["molecule_parent"]

    assert plan["sinks"] == ["ortholog_taxon"]

    assert len(plan["outputs"]) == 1
    assert plan["outputs"][0]["key"] == [
        "molecule_parent_chembl_id", "ortholog_taxon_id",
    ]


def test_truncation(specification):

    plan = compiler.compile_spec(specification)

    for output in plan["outputs"]:

        source = output["source"]

        names = [
            feature["name"]
            for feature in output["features"]
        ]

        if source not in {"molecule", "molecule_parent"}:

            assert all(
                "interaction_" not in name
                and "pchembl" not in name
                for name in names
            )

        if source == "target_protein":

            assert all(
                "component_" not in name
                and "target_type_" not in name
                for name in names
            )


def test_sink_selection_does_not_change_features(
    specification,
):

    original = compiler.compile_spec(specification)

    specification["metapath"]["sinks"] = []

    reduced = compiler.compile_spec(specification)

    expected = {
        output["table"]: output
        for output in original["outputs"]
        if output["sink"] == "ortholog_taxon"
    }

    actual = {
        output["table"]: output
        for output in reduced["outputs"]
    }

    assert actual == expected


def test_exclusions(specification):

    specification["refinements"]["exclusions"] = [
        {"essentiality": "unknown"},
    ]

    plan = compiler.compile_spec(specification)

    for output in plan["outputs"]:

        assert all(
            m["refinement"].get("essentiality") != "unknown"
            for m in output["metapaths"]
        )

    assert plan["excluded_metapaths"]


def test_structural_subsumption(specification):

    plan = compiler.compile_spec(specification)

    output = next(
        row
        for row in plan["outputs"]
        if row["table"] == "target_to_ortholog_taxon"
    )

    metapaths = {
        m["suffix"]: m
        for m in output["metapaths"]
    }

    refined = metapaths[
        "coverage_pass__rank_pseudo_rbh"
    ]

    for parent in (
        "all",
        "coverage_pass",
        "rank_pseudo_rbh",
    ):

        assert (
            metapaths[parent]["metapath_id"]
            in refined["subsumed_by"]
        )


def test_unique_feature_names(specification):

    plan = compiler.compile_spec(specification)

    for output in plan["outputs"]:

        names = [
            f["name"]
            for f in output["features"]
        ]

        assert len(names) == len(set(names))


def test_invalid_cross(specification):

    specification["refinements"]["crosses"].append(
        ["rank", "nonexistent"]
    )

    with pytest.raises(ValueError):

        compiler.compile_spec(specification)


def test_invalid_reducer(specification):

    specification["features"]["aligns"][
        "max_identity"
    ]["reduce"] = "nonexistent"

    with pytest.raises(ValueError):

        compiler.compile_spec(specification)


@pytest.mark.parametrize(
    "spec_path",
    sorted((ROOT / "assets").glob("metapaths*.yaml")),
    ids=lambda path: path.stem,
)
def test_distributed_specifications(spec_path):

    spec = yaml.safe_load(spec_path.read_text())

    plan = compiler.compile_spec(spec)

    assert plan == compiler.compile_spec(spec)

    assert "molecule_parent" in plan["sources"]
    assert "ortholog_taxon" in plan["sinks"]

    assert plan["outputs"]

    tables = [output["table"] for output in plan["outputs"]]
    assert len(tables) == len(set(tables))

    for output in plan["outputs"]:

        names = [
            feature["name"]
            for feature in output["features"]
        ]

        assert names
        assert len(names) == len(set(names))

        expected_keys = list(dict.fromkeys(
            plan["keys"][output["source"]]
            + plan["keys"][output["sink"]]
        ))

        assert output["key"] == expected_keys
