"""End-to-end check of the DIAMOND step and hit ranking with the real `diamond` binary.

Builds a toy proteome and toy "ChEMBL target" sequences with known relationships, runs
BuildDiamondDB -> Diamond -> RankHits through Nextflow, and checks the output
schema, the coordinate-based coverage and the ranks. Skipped if `diamond`, `nextflow` or `carabiner` is not available, unless REQUIRE_INTEGRATION_TESTS=1 (as in CI), when it fails.

Run with: pytest test/test_diamond_hits.py
"""

import importlib.util
import os
import random
import shutil
import subprocess
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parent.parent

MISSING_TOOLS = (
    shutil.which("diamond") is None
    or shutil.which("nextflow") is None
    or importlib.util.find_spec("carabiner") is None  # rank-hits.py imports it
)
# In CI set REQUIRE_INTEGRATION_TESTS=1 so that missing tools fail the run instead of silently skipping
REQUIRED = bool(os.environ.get("REQUIRE_INTEGRATION_TESTS"))

pytestmark = pytest.mark.skipif(
    MISSING_TOOLS and not REQUIRED,
    reason="needs diamond and nextflow on PATH, and carabiner installed (set REQUIRE_INTEGRATION_TESTS=1 to fail instead of skip)",
)

AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"
EXPECTED_COLUMNS = [
    "target_protein_uniprot_id",
    "ortholog_uniprot_id",
    "target_protein_accession",
    "ortholog_accession",
    "target_protein_length",
    "ortholog_length",
    "orthology_alignment_length",
    "orthology_identity",
    "orthology_gap_openings",
    "orthology_mismatches",
    "orthology_e_value",
    "orthology_bit_score",
    "orthology_aln_target_start",
    "orthology_aln_target_end",
    "orthology_aln_ortholog_start",
    "orthology_aln_ortholog_end",
    "orthology_raw_score",
    "orthology_target_coverage",
    "orthology_ortholog_coverage",
]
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


def random_protein(rng, length):
    return "".join(rng.choice(AMINO_ACIDS) for _ in range(length))


def mutate(rng, seq, fraction):
    return "".join(rng.choice(AMINO_ACIDS) if rng.random() < fraction else aa for aa in seq)


def write_fasta(path, records):
    path.write_text("".join(f">{name}\n{seq}\n" for name, seq in records))


@pytest.fixture(scope="module")
def results(tmp_path_factory):
    if MISSING_TOOLS:
        pytest.fail("REQUIRE_INTEGRATION_TESTS is set but diamond, nextflow or carabiner is not available")
    work = tmp_path_factory.mktemp("diamond-hits")
    rng = random.Random(7)
    t1, t2, t3, t4 = (random_protein(rng, 300) for _ in range(4))

    # (accession, sequence) of the query organism's proteome
    proteome = [
        ("tr|P1|P1_TEST", mutate(rng, t1, 0.10)),                                    # close to T1
        ("tr|P2|P2_TEST", mutate(rng, t1, 0.35)),                                    # distant from T1
        ("tr|P3|P3_TEST", mutate(rng, t2[:150] + random_protein(rng, 25) + t2[150:], 0.05)),  # insertion: gapped alignment
        ("tr|P4|P4_TEST", mutate(rng, t3[100:], 0.05)),                              # lacks T3's N-terminus
    ] + [(f"tr|R{i}|R{i}_TEST", random_protein(rng, 280)) for i in range(5)]

    # (accession, sequence) of the target sequences; T5 is a mouse relative of T1, T4 matches nothing
    targets = [
        ("sp|T1|T1_HUMAN", t1), ("sp|T2|T2_HUMAN", t2), ("sp|T3|T3_HUMAN", t3),
        ("sp|T4|T4_HUMAN", t4), ("sp|T5|T5_MOUSE", mutate(rng, t1, 0.05)),
    ]
    write_fasta(work / "proteome.fasta", proteome)
    write_fasta(work / "targets.fasta", targets)
    records = [
        ("T1", 9606), ("T2", 9606), ("T3", 9606),
        ("T4", 9606), ("T5", 10090),
    ]
    (work / "targets").mkdir()
    (work / "components").mkdir()
    pd.DataFrame([
        {"target_taxon_id": taxon, "target_chembl_id": f"CHEMBL_{acc}"}
        for acc, taxon in records
    ]).to_parquet(work / "targets/data.parquet", index=False)
    pd.DataFrame([
        {"target_chembl_id": f"CHEMBL_{acc}", "target_protein_uniprot_id": acc}
        for acc, _ in records
    ]).to_parquet(work / "components/data.parquet", index=False)

    # modules run ${projectDir}/bin/py/*.py, and projectDir is the folder of the main script
    (work / "bin").symlink_to(ROOT / "bin")
    (work / "main.nf").write_text(f"""
nextflow.enable.dsl = 2
include {{ BuildDiamondDB; Diamond }} from '{ROOT}/modules/diamond.nf'
include {{ RankHits }} from '{ROOT}/modules/orthology.nf'

workflow {{
    BuildDiamondDB( Channel.of( tuple( "1", file("{work}/proteome.fasta") ) ) )
    Diamond(
        BuildDiamondDB.out.map {{ v -> tuple( v[0], v[1], file("{work}/targets.fasta") ) }},
        Channel.value( params.diamond_evalue ),
        Channel.value( params.diamond_max_hits ),
    )
    RankHits(
        Diamond.out.data
            .combine(Channel.fromPath("{work}/targets", type: 'dir'))
            .combine(Channel.fromPath("{work}/components", type: 'dir')),
        Channel.value( file(
            "{ROOT}/bin/py/rank-hits.py", 
            checkIfExists: true,
        ) ),
        Channel.value( params.diamond_max_hits ),
        file("{ROOT}/assets/placeholder", checkIfExists: true),
        Channel.value( params.afdb_clusters != null ),
    )
}}
""")
    (work / "nextflow.config").write_text(f"""
    params {{
        outputs = '{work}/out'
        diamond_evalue = 1e-2
        diamond_max_hits = 0
        afdb_clusters = null
    }}

    process {{
        withName: RankHits {{
            publishDir = [
                path: '{work}/out/tables/orthology/ortholog_taxon_id=1',
                mode: 'copy',
            ]
        }}
    }}
    """)
    run = subprocess.run(
        ["nextflow", "run", "main.nf", "-c", "nextflow.config"],
        cwd=work, capture_output=True, text=True,
        env={**os.environ, "NXF_ANSI_LOG": "false"},
    )
    if run.returncode != 0:
        # show everything needed to debug a failed CI run from the log alone
        log = work / ".nextflow.log"
        task_errors = "\n".join(
            f"--- {path.relative_to(work)}\n{path.read_text()[-2000:]}"
            for path in sorted(work.glob("work/*/*/.command.err")) if path.stat().st_size
        )
        pytest.fail(
            f"nextflow exited with {run.returncode}\n"
            f"--- stdout\n{run.stdout}\n--- stderr\n{run.stderr}\n"
            f"--- task stderr\n{task_errors}\n"
            f"--- .nextflow.log (tail)\n{log.read_text()[-3000:] if log.exists() else '(none)'}",
            pytrace=False,
        )
    out = work / "out"

    return (
        pd.read_csv(
            out / "diamond" / "hits" / "1.hits.tsv.gz",
            sep="\t",
        ),
        pd.read_parquet(
            out / "tables" / "orthology"
            / "ortholog_taxon_id=1" / "ranked.parquet",
        ),
    )


def row(df, target, ortholog, **where):
    mask = (df["target_protein_uniprot_id"] == target) & (df["ortholog_uniprot_id"] == ortholog)
    for k, v in where.items():
        mask &= df[k] == v
    assert mask.sum() == 1, (target, ortholog, mask.sum())
    return df[mask].iloc[0]


def test_raw_hit_schema(results):
    hits, _ = results
    assert list(hits.columns) == EXPECTED_COLUMNS
    assert hits["orthology_raw_score"].dtype.kind == "i"  # integer raw scores avoid rounding ties
    assert not hits.duplicated(["target_protein_uniprot_id", "ortholog_uniprot_id"]).any()  # one HSP per pair


def test_coverage_is_coordinate_based_and_bounded(results):
    hits, _ = results
    assert (hits["orthology_target_coverage"] > 0).all() and (hits["orthology_target_coverage"] <= 1).all()
    assert (hits["orthology_ortholog_coverage"] > 0).all() and (hits["orthology_ortholog_coverage"] <= 1).all()
    span_t = hits["orthology_aln_target_end"] - hits["orthology_aln_target_start"] + 1
    span_o = hits["orthology_aln_ortholog_end"] - hits["orthology_aln_ortholog_start"] + 1
    # awk prints 6 significant digits, so allow for that rounding
    assert (hits["orthology_target_coverage"] - span_t / hits["target_protein_length"]).abs().max() < 1e-5
    assert (hits["orthology_ortholog_coverage"] - span_o / hits["ortholog_length"]).abs().max() < 1e-5

    # a subject insertion makes the gapped alignment longer than the target: the old formula exceeded 1
    gapped = row(hits, "T2", "P3")
    assert gapped["orthology_alignment_length"] / gapped["target_protein_length"] > 1
    assert gapped["orthology_target_coverage"] > 0.9

    # P4 lacks T3's N-terminus: the target is partly covered, the ortholog fully
    truncated = row(hits, "T3", "P4")
    assert 0.6 < truncated["orthology_target_coverage"] < 0.75
    assert truncated["orthology_ortholog_coverage"] > 0.95


def test_unrelated_target_has_no_hits(results):
    hits, ranked = results
    assert "T4" not in set(hits["target_protein_uniprot_id"])
    assert "T4" not in set(ranked["target_protein_uniprot_id"])


def test_ranked_table_keeps_every_hit_and_the_schema(results):

    hits, ranked = results

    assert list(ranked.columns) == (
        EXPECTED_COLUMNS
        + RANK_COLUMNS
        + COVERAGE_COLUMNS
        + AFDB_COLUMNS
    )

    assert len(ranked) == len(hits)

    assert not ranked["orthology_forward_hit_limit_reached"].any()
    assert not ranked["orthology_reverse_rank_uncertain"].any()

    # AFDB was not supplied: columns must exist but be null.
    assert ranked[AFDB_COLUMNS].isna().all().all()


def test_ranks_and_restricted_reciprocity(results):
    _, ranked = results
    close, distant = row(ranked, "T1", "P1"), row(ranked, "T1", "P2")
    assert close["orthology_forward_rank"] == 1 and distant["orthology_forward_rank"] == 2
    assert close["orthology_is_best_forward_hit"] and not distant["orthology_is_best_forward_hit"]
    assert close["orthology_raw_score"] > distant["orthology_raw_score"]
    assert distant["orthology_forward_relative_bit_score"] < 1 == close["orthology_forward_relative_bit_score"]
    # P1 is the best hit of the human T1 AND of the mouse T5, each ranked within its own species
    assert close["orthology_is_restricted_rbh"]
    mouse = row(ranked, "T5", "P1")
    assert mouse["target_taxon_id"] == 10090 and mouse["orthology_reverse_rank"] == 1 and mouse["orthology_is_restricted_rbh"]
    assert close["target_taxon_id"] == 9606
    # P2's best human target is T1 but T1's best ortholog is P1: not reciprocal
    assert row(ranked, "T1", "P2")["orthology_reverse_rank"] == 1
    assert not distant["orthology_is_restricted_rbh"]


def test_derived_coverage_metrics(results):

    _, ranked = results

    ct = ranked["orthology_target_coverage"]
    co = ranked["orthology_ortholog_coverage"]

    geometric = (ct * co) ** 0.5

    assert ranked["orthology_geometric_coverage"].tolist() == (
        pytest.approx(geometric.tolist())
    )

    assert ranked["orthology_min_coverage"].tolist() == (
        pytest.approx(
            ranked[[
                "orthology_target_coverage",
                "orthology_ortholog_coverage",
            ]].min(axis=1).tolist()
        )
    )

    lengths = ranked[[
        "target_protein_length",
        "ortholog_length",
    ]]

    assert ranked["orthology_length_ratio"].tolist() == (
        pytest.approx(
            (lengths.min(axis=1) / lengths.max(axis=1)).tolist()
        )
    )

    assert ranked["orthology_coverage_adjusted_identity"].tolist() == (
        pytest.approx(
            (ranked["orthology_identity"] * geometric).tolist()
        )
    )

    assert ranked[COVERAGE_COLUMNS].notna().all().all()

    assert (
        (ranked[COVERAGE_COLUMNS] >= 0)
        & (ranked[COVERAGE_COLUMNS] <= 1)
    ).all().all()