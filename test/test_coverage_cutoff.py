"""Tests for bin/py/get-coverage-cutoff.py and bin/py/describe.py.

Run with: pytest test/test_coverage_cutoff.py
"""

import subprocess
import sys

import numpy as np
import pandas as pd
import pytest

from conftest import BIN_PY

FALLBACK = 0.5


@pytest.fixture
def find_coverage_nadir(coverage_cutoff_module):
    return lambda values: coverage_cutoff_module.find_coverage_nadir(values, fallback=FALLBACK)


def bimodal(n=2000, seed=0):
    rng = np.random.default_rng(seed)
    return np.clip(np.concatenate([rng.normal(0.25, 0.05, n), rng.normal(0.9, 0.04, n)]), 0.01, 1.0)


def test_cutoff_is_inferred_between_two_populations(find_coverage_nadir):
    density, (cutoff, log_density), method = find_coverage_nadir(bimodal())
    assert method == "inferred"
    assert 0.3 < cutoff < 0.85
    assert np.isfinite(log_density)
    assert list(density.columns) == ["cutoff", "logprob"] and len(density) == 10_000


def test_inference_is_deterministic(find_coverage_nadir):
    values = bimodal()
    assert find_coverage_nadir(values)[1][0] == find_coverage_nadir(values)[1][0]  # random_state is fixed


@pytest.mark.parametrize("values", [[0.7] * 50, [0.1, 0.2, 0.3], []])
def test_constant_or_tiny_populations_use_the_fallback(find_coverage_nadir, values):
    density, (cutoff, log_density), method = find_coverage_nadir(values)
    assert method == "fallback_insufficient_data"
    assert density is None and cutoff == FALLBACK and np.isnan(log_density)


def test_non_finite_values_are_ignored(find_coverage_nadir):
    values = np.concatenate([bimodal(), [np.nan, np.inf]])
    assert find_coverage_nadir(values)[2] == "inferred"


def test_no_interior_minimum_uses_the_fallback(find_coverage_nadir, monkeypatch, coverage_cutoff_module):
    # a monotonically decreasing log density has no interior minimum
    monkeypatch.setattr(
        coverage_cutoff_module, "argrelextrema", lambda *args, **kwargs: (np.array([], dtype=int),)
    )
    density, (cutoff, _), method = find_coverage_nadir(bimodal())
    assert method == "fallback_no_minimum"
    assert cutoff == FALLBACK and density is not None  # the density is still returned for plotting


def ranked_like_table(n=600, seed=1):
    rng = np.random.default_rng(seed)
    cols = {
        "orthology_alignment_length": rng.integers(50, 400, 2 * n),
        "orthology_mismatches": rng.integers(0, 100, 2 * n),
        "orthology_gap_openings": rng.integers(0, 10, 2 * n),
        "orthology_identity": rng.uniform(0.2, 0.95, 2 * n),
        "orthology_target_coverage": bimodal(n, seed),
        "orthology_e_value": 10 ** rng.uniform(-30, -2, 2 * n),
        "orthology_bit_score": rng.uniform(30, 500, 2 * n),
        "target_taxon_id": 9606,
        "target_protein_uniprot_id": [f"T{i % 50}" for i in range(2 * n)],
        "ortholog_taxon_id": rng.choice([83332, 224308], 2 * n),
        "ortholog_uniprot_id": [f"O{i}" for i in range(2 * n)],
    }
    return pd.DataFrame(cols)


def test_script_end_to_end(tmp_path, coverage_cutoff_module):
    pytest.importorskip("carabiner.mpl")
    full = ranked_like_table()
    full.to_csv(tmp_path / "full.tsv", sep="\t", index=False)
    full[full["orthology_identity"] > 0.5].to_csv(tmp_path / "rbh.tsv", sep="\t", index=False)
    run = subprocess.run(
        [sys.executable, str(BIN_PY / "get-coverage-cutoff.py"), "full.tsv", "rbh.tsv", str(FALLBACK)],
        cwd=tmp_path, capture_output=True, text=True,
    )
    assert run.returncode == 0, run.stderr
    cutoff = float((tmp_path / "coverage-cutoff.txt").read_text())
    method = pd.read_csv(tmp_path / "coverage-cutoff-method.csv")
    assert method.loc[0, "method"] == "inferred" and method.loc[0, "cutoff"] == pytest.approx(cutoff)
    assert 0.3 < cutoff < 0.85
    # the file names the Nextflow process publishes
    produced = {p.name for p in (tmp_path / "plots").iterdir()}
    for stem in ["cov-cutoff", "cov-cutoff2", "cov-cutoff-rbh", "cov-cutoff-loglik"]:
        assert f"{stem}.png" in produced and f"{stem}.csv" in produced, stem
    assert "rbh-before-after-hist.pdf" in produced and "rbh-before-after-hist.csv" in produced


def test_script_end_to_end_with_fallback_still_writes_all_outputs(tmp_path, coverage_cutoff_module):
    # constant coverage: no density can be fitted, which must not break the plots or the outputs
    pytest.importorskip("carabiner.mpl")
    full = ranked_like_table().assign(
        orthology_target_coverage=0.8
    )
    full.to_csv(tmp_path / "full.tsv", sep="\t", index=False)
    full.to_csv(tmp_path / "rbh.tsv", sep="\t", index=False)
    run = subprocess.run(
        [sys.executable, str(BIN_PY / "get-coverage-cutoff.py"), "full.tsv", "rbh.tsv", str(FALLBACK)],
        cwd=tmp_path, capture_output=True, text=True,
    )
    assert run.returncode == 0, run.stderr
    assert float((tmp_path / "coverage-cutoff.txt").read_text()) == FALLBACK
    assert pd.read_csv(tmp_path / "coverage-cutoff-method.csv").loc[0, "method"] == "fallback_insufficient_data"
    assert (tmp_path / "plots" / "cov-cutoff.png").exists()


def test_describe_script_end_to_end(
    tmp_path,
    coverage_cutoff_module,
):
    pytest.importorskip("carabiner.mpl")

    full = ranked_like_table()

    orthologs = full[
        ["ortholog_uniprot_id", "ortholog_taxon_id"]
    ].drop_duplicates()

    orthology = full.drop(
        columns=["ortholog_taxon_id"]
    )

    orthology.to_csv(
        tmp_path / "orthology.tsv",
        sep="\t",
        index=False,
    )

    orthologs.to_csv(
        tmp_path / "orthologs.tsv",
        sep="\t",
        index=False,
    )

    run = subprocess.run(
        [
            sys.executable,
            str(BIN_PY / "describe.py"),
            "orthology.tsv",
            "orthologs.tsv",
        ],
        cwd=tmp_path,
        capture_output=True,
        text=True,
    )

    assert run.returncode == 0, run.stderr

    assert (
        tmp_path / "plots" / "alignment-metrics.png"
    ).exists()


def test_importing_the_modules_has_no_side_effects(tmp_path):
    # importing must not create files or touch the environment; only running a script as an executable may
    code = (
        "import os, sys; sys.path.insert(0, %r); before = dict(os.environ); "
        "import coverage_cutoff, importlib.util as u; "
        "s = u.spec_from_file_location('m', %r); m = u.module_from_spec(s); s.loader.exec_module(m); "
        "assert dict(os.environ) == before, 'environment modified'"
    ) % (str(BIN_PY), str(BIN_PY / "get-coverage-cutoff.py"))
    run = subprocess.run([sys.executable, "-I", "-c", code], cwd=tmp_path, capture_output=True, text=True)
    assert run.returncode == 0, run.stderr
    assert list(tmp_path.iterdir()) == []
