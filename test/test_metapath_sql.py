import csv
import importlib.util
import os
import shutil
import subprocess
from pathlib import Path

import pytest
import yaml


ROOT = Path(__file__).resolve().parents[1]


def load_module(name, filename):

    loader = importlib.util.spec_from_file_location(
        name,
        ROOT / "bin" / "py" / filename,
    )

    module = importlib.util.module_from_spec(loader)
    loader.loader.exec_module(module)

    return module


compiler = load_module(
    "compile_metapaths",
    "compile-metapaths.py",
)

generator = load_module(
    "generate_metapath_sql",
    "generate-metapath-sql.py",
)


DUCKDB = shutil.which("duckdb")
if DUCKDB is None and os.environ.get("REQUIRE_INTEGRATION_TESTS") == "1":
    raise RuntimeError("DuckDB CLI is required for integration tests")


pytestmark = pytest.mark.skipif(
    DUCKDB is None,
    reason="DuckDB CLI is not installed",
)


def execute_sql(sql, directory):

    subprocess.run(
        [
            DUCKDB,
            "-bail",
            ":memory:",
        ],
        input=sql,
        text=True,
        cwd=directory,
        check=True,
        capture_output=True,
    )


@pytest.fixture
def plan():

    spec = yaml.safe_load(
        (ROOT / "assets" / "metapaths.yaml").read_text()
    )

    spec["metapath"]["sources"] = ["molecule"]

    spec["metapath"]["sinks"] = [
        "ortholog",
    ]

    # Keep this fixture small, while exercising every
    # important feature-generation mechanism.

    spec["predicates"] = {

        "interacts": {

            "interaction": {

                "inhibitory": (
                    "interaction_mechanism_is_inhibitor IS TRUE"
                ),

            },

        },

        "ortholog": {

            "essentiality": {

                "essential": (
                    "ortholog_is_essential IS TRUE"
                ),

                "nonessential": (
                    "ortholog_is_essential IS FALSE"
                ),

                "unknown": (
                    "ortholog_is_essential IS NULL"
                ),

            },

        },

    }

    spec["features"] = {

        "ortholog": {

            "n_orthologs": {
                "reduce": "count",
            },

        },

        "aligns": {

            "max_identity": {

                "value": "orthology_identity",

                "reduce": "max",

            },

            "mean_identity": {

                "value": "orthology_identity",

                "reduce": ["max", "avg"],

            },

        },

        "interacts": {

            "pchembl_at_max_identity": {

                "value": "interaction_pchembl_max",

                "select_by": "orthology_identity",

            },

        },

    }

    spec["refinements"] = {

        "singles": True,

        "crosses": [
            ["interaction", "essentiality"],
        ],

        "exclusions": [],

    }

    return compiler.compile_spec(spec)


ROUTES = """
CREATE TEMP TABLE molecule_routes AS

SELECT *
FROM (

    VALUES

    ('M1', 1, 'O1', 'T1', 'P1', 9606, 1,
        0.8, NULL, FALSE, TRUE),

    ('M1', 1, 'O1', 'T2', 'P2', 9606, 2,
        0.4, 9.0, TRUE, TRUE),

    ('M1', 1, 'O1', 'T2', 'P2', 9606, 2,
        0.4, 9.0, TRUE, TRUE),

    ('M1', 1, 'O2', 'T3', 'P3', 9606, 3,
        0.6, 8.0, FALSE, NULL),

    ('M1', 1, 'O2', 'T4', 'P4', 9606, 4,
        0.6, 7.0, FALSE, NULL)

) AS routes (

    molecule_chembl_id,
    ortholog_taxon_id,
    ortholog_uniprot_id,
    target_chembl_id,
    target_protein_uniprot_id,
    target_taxon_id,
    target_protein_component_id,
    orthology_identity,
    interaction_pchembl_max,
    interaction_mechanism_is_inhibitor,
    ortholog_is_essential

);
"""


def read_tsv(path):

    with open(path) as handle:

        return list(
            csv.DictReader(
                handle,
                delimiter="\\t".encode().decode("unicode_escape"),
            )
        )


def test_route_reduction(tmp_path, plan):

    (tmp_path / "features").mkdir()

    sql = generator.generate_source_sql(
        plan,
        "molecule",
    )

    execute_sql(

        ROUTES

        + sql

        + """
        COPY (

            SELECT *
            FROM read_parquet(
                'features/molecule_to_ortholog_taxon.parquet'
            )

        ) TO 'taxa.tsv' (
            FORMAT CSV,
            HEADER,
            DELIMITER '\\t'
        );

        COPY (

            SELECT *
            FROM read_parquet(
                'features/molecule_to_ortholog.parquet'
            )

            ORDER BY ortholog_uniprot_id

        ) TO 'endpoints.tsv' (
            FORMAT CSV,
            HEADER,
            DELIMITER '\\t'
        );
        """,

        tmp_path,

    )

    taxa = read_tsv(
        tmp_path / "taxa.tsv"
    )

    endpoints = read_tsv(
        tmp_path / "endpoints.tsv"
    )

    assert len(taxa) == 1

    assert len(endpoints) == 2

    row = taxa[0]

    # Predicate evaluation must precede route reduction.
    assert float(
        row["max_identity__all"]
    ) == pytest.approx(0.8)

    assert float(
        row["max_identity__interaction_inhibitory"]
    ) == pytest.approx(0.4)

    # Repeated ChEMBL annotations must not increase
    # the number of distinct orthologs.
    assert int(
        row["n_orthologs__all"]
    ) == 2

    assert int(
        row["n_orthologs__interaction_inhibitory"]
    ) == 1

    # Average of distinct endpoint maxima: (0.8 + 0.6) / 2.
    assert float(
        row["mean_identity__all"]
    ) == pytest.approx(0.7)

    # A missing value on the winning route remains missing.
    assert (
        row["pchembl_at_max_identity__all"] == ""
    )

    assert float(
        row["pchembl_at_max_identity__all__score"]
    ) == pytest.approx(0.8)

    assert float(
        row[
            "pchembl_at_max_identity__interaction_inhibitory"
        ]
    ) == pytest.approx(9.)

    # Unknown essentiality is not false.
    assert int(
        row["n_orthologs__essentiality_essential"]
    ) == 1

    assert int(
        row["n_orthologs__essentiality_unknown"]
    ) == 1

    assert (
        row["n_orthologs__essentiality_nonessential"]
        == ""
    )

    # T3 wins the identity tie against T4.
    assert float(
        endpoints[1]["pchembl_at_max_identity__all"]
    ) == pytest.approx(8.)


def test_empty_route_table(tmp_path, plan):

    (tmp_path / "features").mkdir()

    sql = generator.generate_source_sql(
        plan,
        "molecule",
    )

    execute_sql(

        ROUTES

        + """
        DELETE FROM molecule_routes;
        """

        + sql

        + """
        COPY (

            SELECT
                COUNT(*) AS n_rows

            FROM read_parquet(
                'features/molecule_to_ortholog_taxon.parquet'
            )

        ) TO 'counts.tsv' (
            FORMAT CSV,
            HEADER,
            DELIMITER '\\t'
        );
        """,

        tmp_path,

    )

    rows = read_tsv(
        tmp_path / "counts.tsv"
    )

    assert int(rows[0]["n_rows"]) == 0


def test_parent_route_reduction(tmp_path, plan):
    (tmp_path / "features").mkdir()
    execute_sql(
        ROUTES
        + """
        UPDATE molecule_routes SET molecule_chembl_id = 'M2'
        WHERE target_chembl_id = 'T2';
        CREATE TEMP VIEW molecule_parent_routes AS
        SELECT *, 'PARENT' AS molecule_parent_chembl_id
        FROM molecule_routes;
        """
        + generator.generate_source_sql(plan, "molecule_parent")
        + """
        COPY (SELECT * FROM read_parquet(
            'features/molecule_parent_to_ortholog_taxon.parquet'
        )) TO 'parent.tsv' (HEADER, DELIMITER '\t');
        """,
        tmp_path,
    )
    rows = read_tsv(tmp_path / "parent.tsv")
    assert len(rows) == 1
    row = rows[0]
    assert row["molecule_parent_chembl_id"] == "PARENT"
    assert int(row["n_orthologs__all"]) == 2
    assert int(row["n_orthologs__interaction_inhibitory"]) == 1
    assert float(row["max_identity__all"]) == pytest.approx(0.8)
    assert float(row["max_identity__interaction_inhibitory"]) == pytest.approx(0.4)
    assert float(row["mean_identity__all"]) == pytest.approx(0.7)
    assert row["pchembl_at_max_identity__all"] == ""


import polars as pl


def write_parquet(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    df = pl.DataFrame(rows)
    if "orthology_afdb_same_cluster" in df.columns:
        df = df.with_columns(
            pl.col("orthology_afdb_same_cluster").cast(pl.Boolean),
            pl.col("target_protein_afdb_cluster_id").cast(pl.String),
            pl.col("ortholog_afdb_cluster_id").cast(pl.String),
        )
    df.write_parquet(path)


def test_source_taxon_context(tmp_path):

    targets = [
        {
            "target_chembl_id": name,
            "target_taxon_id": taxon,
            "target_type": "SINGLE PROTEIN",
            "target_is_mechanism": True,
        }
        for name, taxon in [
            ("A", 9606),
            ("B", 10090),
            ("C", None),
        ]
    ]

    components = [
        {
            "target_chembl_id": name,
            "target_protein_component_id": i,
            "target_protein_uniprot_id": "P1",
            "target_protein_search_id": "P1",
            "target_protein_taxon_id": 9606,
            "target_protein_is_homologue": 0,
        }
        for i, name in enumerate(
            ["A", "B", "C"],
            start=1,
        )
    ]

    common = {

        "target_protein_uniprot_id": "P1",

        "target_protein_search_id": "P1",

        "ortholog_uniprot_id": "O1",

        "target_protein_length": 100,

        "ortholog_length": 100,

        "orthology_identity": 0.8,

        "orthology_bit_score": 100.,

        "orthology_raw_score": 200,

        "orthology_e_value": 1e-20,

        "orthology_target_coverage": 1.,

        "orthology_ortholog_coverage": 1.,

        "orthology_geometric_coverage": 1.,

        "orthology_min_coverage": 1.,

        "orthology_length_ratio": 1.,

        "orthology_coverage_adjusted_identity": 0.8,

        "orthology_forward_rank": 1,

        "orthology_reverse_rank_uncertain": False,

        "orthology_forward_relative_bit_score": 1.,

        "orthology_forward_hit_limit_reached": False,

        "orthology_is_best_forward_hit": True,

        "orthology_pass_coverage": True,

        "target_protein_afdb_cluster_id": None,

        "ortholog_afdb_cluster_id": None,

        "orthology_afdb_same_cluster": None,

    }

    alignments = [

        {
            **common,
            "target_taxon_id": 9606,
            "orthology_reverse_rank": 1,
            "orthology_reverse_relative_bit_score": 1.,
            "orthology_is_pseudo_rbh": True,
            "orthology_is_restricted_rbh": True,
        },

        {
            **common,
            "target_taxon_id": 10090,
            "orthology_reverse_rank": 2,
            "orthology_reverse_relative_bit_score": 0.9,
            "orthology_is_pseudo_rbh": False,
            "orthology_is_restricted_rbh": False,
        },

    ]

    write_parquet(
        tmp_path / "targets/target_bucket=0/data.parquet",
        targets,
    )

    write_parquet(
        tmp_path / "components/target_bucket=0/data.parquet",
        components,
    )

    write_parquet(
        tmp_path / "orthology.parquet",
        alignments,
    )

    relations = (
        ROOT
        / "bin"
        / "sql"
        / "metapath-relations.sql"
    ).read_text()

    execute_sql(

        """
        SET VARIABLE taxon_id = 562;

        CREATE TEMP TABLE essentiality (

            ortholog_taxon_id BIGINT,

            ortholog_uniprot_id VARCHAR,

            ortholog_is_essential BOOLEAN

        );
        """

        + relations

        + """
        COPY (

            SELECT

                target_chembl_id,

                orthology_identity,

                orthology_is_pseudo_rbh,

                orthology_is_restricted_rbh,

                ortholog_is_essential

            FROM target_routes

            ORDER BY target_chembl_id

        ) TO 'contexts.tsv' (
            FORMAT CSV,
            HEADER,
            DELIMITER '\\t'
        );
        """,

        tmp_path,

    )

    rows = read_tsv(
        tmp_path / "contexts.tsv"
    )

    assert len(rows) == 3

    assert [
        r["target_chembl_id"]
        for r in rows
    ] == [
        "A", "B", "C",
    ]

    assert [
        r["orthology_is_restricted_rbh"]
        for r in rows
    ] == [
        "true", "false", "",
    ]

    assert [
        r["orthology_is_pseudo_rbh"]
        for r in rows
    ] == [
        "true", "false", "",
    ]

    assert all(
        float(r["orthology_identity"]) == 0.8
        for r in rows
    )

    assert all(
        r["ortholog_is_essential"] == ""
        for r in rows
    )
@pytest.mark.parametrize("source", ["molecule", "molecule_parent"])
def test_physical_bucket_reduction(tmp_path, plan, source):
    from polars.testing import assert_frame_equal

    (tmp_path / "features").mkdir()
    fixture = ROUTES.replace("molecule_routes", "fixture_routes")
    setup = fixture + """
    CREATE TEMP TABLE target_routes AS
    SELECT DISTINCT * EXCLUDE (
        molecule_chembl_id, interaction_pchembl_max,
        interaction_mechanism_is_inhibitor
    )
    FROM fixture_routes;
    """
    execute_sql(setup + """
    COPY (
        SELECT DISTINCT
            CASE WHEN target_chembl_id = 'T2' THEN 'CHEMBL12'
                 ELSE 'CHEMBL11' END AS molecule_chembl_id,
            'CHEMBL3' AS molecule_parent_chembl_id,
            target_chembl_id, interaction_pchembl_max,
            interaction_mechanism_is_inhibitor,
            0 AS molecule_bucket,
            CASE WHEN target_chembl_id = 'T2' THEN 1 ELSE 0 END AS target_bucket
        FROM fixture_routes
        UNION ALL
        SELECT DISTINCT 'CHEMBL13', 'CHEMBL4', target_chembl_id,
            interaction_pchembl_max, interaction_mechanism_is_inhibitor, 1, 0
        FROM fixture_routes WHERE target_chembl_id = 'T1'
    ) TO 'interactions' (
        FORMAT PARQUET, PARTITION_BY (molecule_bucket, target_bucket)
    );

    COPY (
        SELECT * FROM (VALUES
            ('CHEMBL11', 'CHEMBL3', 0),
            ('CHEMBL12', 'CHEMBL3', 0),
            ('CHEMBL13', 'CHEMBL4', 1)
        ) AS t(molecule_chembl_id, molecule_parent_chembl_id, molecule_bucket)
    ) TO 'molecules' (FORMAT PARQUET, PARTITION_BY (molecule_bucket));
    """, tmp_path)

    setup += "SET VARIABLE molecule_buckets = 3;\n"
    setup += (ROOT / "bin/sql/metapath-molecule-relations.sql").read_text()

    execute_sql(setup + generator.generate_source_sql(plan, source), tmp_path)
    expected = {}
    for path in (tmp_path / "features").glob("*.parquet"):
        expected[path.name] = pl.read_parquet(path)
        path.unlink()

    execute_sql(
        setup + generator.generate_partitioned_source_sql(plan, source, buckets=3),
        tmp_path,
    )
    for filename, frame in expected.items():
        keys = next(
            row["key"] for row in plan["outputs"]
            if row["table"] + ".parquet" == filename
        )
        actual = pl.read_parquet(tmp_path / "features" / filename)
        assert_frame_equal(actual.sort(keys), frame.sort(keys))
