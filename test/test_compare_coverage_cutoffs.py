"""Smoke test for scripts/compare_coverage_cutoffs.py on synthetic ranked hits."""

import importlib.util
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

pytest.importorskip("sklearn")
pytest.importorskip("scipy")

SCRIPT = Path(__file__).resolve().parent.parent / "scripts" / "compare_coverage_cutoffs.py"


def synthetic_hits(seed=0, n_targets=800):
    rng = np.random.default_rng(seed)
    rows = []
    for target in range(n_targets):
        n_hits = int(rng.integers(1, 40))
        # the best hit tends to cover well; later hits are weaker and more partial
        coverage = np.sort(
            np.clip(rng.beta(2, 5, size=n_hits) + np.linspace(0.5, 0, n_hits), 0.01, 1.0)
        )[::-1]
        for rank, cov in enumerate(coverage, start=1):
            length = 300
            rows.append({
                "target_length": length,
                # legacy coverage (gapped alignment length / target length) is at least the new coordinate-based one
                "alignment_length": int(round(cov * length)) + int(rng.integers(0, 15)),
                "target_uniprot_id": f"T{target}",
                "ortholog_uniprot_id": f"O{target}_{rank}",
                "target_ortholog_coverage": cov,
                "target_ortholog_identity": rng.uniform(0.2, 0.9),
                "forward_rank": rank,
                "is_best_hit": rank == 1,
                "is_restricted_rbh": rank == 1 and rng.random() < 0.5,
            })
    return pd.DataFrame(rows)


def load_script():
    spec = importlib.util.spec_from_file_location("compare_coverage_cutoffs", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_script_reports_every_population(tmp_path):
    table = tmp_path / "1-hits-ranked.tsv.gz"
    hits = synthetic_hits()
    hits.to_csv(table, sep="\t", index=False)
    run = subprocess.run(
        [sys.executable, str(SCRIPT), str(table)], capture_output=True, text=True, check=True
    )
    result = pd.read_csv(pd.io.common.StringIO(run.stdout), sep="\t")
    populations = ["all hits", "forward_rank <= 50", "forward_rank <= 5", "best hits", "restricted RBH"]
    assert set(result["coverage_metric"]) == {"new", "legacy"}
    for metric in ["new", "legacy"]:  # the same populations are evaluated with both coverage metrics
        sub = result[result["coverage_metric"] == metric]
        assert list(sub["population"]) == populations
        assert sub["n_hits"].is_monotonic_decreasing
        assert sub.iloc[0]["n_hits"] == len(hits)
        assert set(sub["cutoff_method"]) <= {"inferred", "fallback_no_minimum", "fallback_insufficient_data"}
        # a stricter cutoff can only reduce what passes, within one population of hits
        assert sub.sort_values("cutoff")["all_hits_passing"].is_monotonic_decreasing
    assert result["cutoff"].between(0, 2).all()  # legacy coverage can exceed 1
    # legacy coverage is the gapped length over the target length, so it is never below the new metric here
    legacy = result[result["coverage_metric"] == "legacy"].set_index("population")
    new = result[result["coverage_metric"] == "new"].set_index("population")
    assert (legacy["median_coverage"] >= new["median_coverage"] - 1e-9).all()


def test_defaults_come_from_nextflow_config():
    module = load_script()
    config = (SCRIPT.parent.parent / "nextflow.config").read_text()
    assert module.config_default("coverage_cutoff_fallback") == float(
        re.search(r"coverage_cutoff_fallback\s*=\s*([0-9.]+)", config).group(1)
    )
    assert module.config_default("min_identity") == float(re.search(r"min_identity\s*=\s*([0-9.]+)", config).group(1))


def test_selection_uses_strict_comparisons_like_filter_target_list():
    # constant coverage cannot be fitted, so the (config) fallback cutoff is used; hits sitting exactly on
    # the cutoff or exactly on the identity threshold must NOT pass (strictly greater, as in the pipeline)
    module = load_script()
    fallback = module.config_default("coverage_cutoff_fallback")
    min_identity = module.config_default("min_identity")
    n = 6
    df = pd.DataFrame({
        "target_ortholog_coverage": [fallback] * n,
        "target_ortholog_identity": [min_identity, min_identity, 0.9, 0.9, 0.9, 0.9],
        "alignment_length": [100 * fallback] * n, "target_length": [100] * n,  # legacy coverage == fallback too
        "forward_rank": [1] * n, "is_best_hit": [True] * n, "is_restricted_rbh": [True] * n,
    })
    result = module.compare(df)
    assert (result["cutoff"] == fallback).all()
    assert (result["all_hits_passing"] == 0).all()  # coverage == cutoff does not pass
    df["target_ortholog_coverage"] = [fallback + 0.1] * n
    df["alignment_length"] = [100 * (fallback + 0.1)] * n
    # constant again, so the fallback cutoff applies; now coverage > cutoff but two hits sit on the identity threshold
    result = module.compare(df)
    assert (result["all_hits_passing"] == 4).all()  # both metrics


def test_script_rejects_tables_without_rank_columns(tmp_path):
    table = tmp_path / "old.tsv.gz"
    pd.DataFrame({"target_ortholog_coverage": [0.5], "target_ortholog_identity": [0.5]}).to_csv(
        table, sep="\t", index=False
    )
    run = subprocess.run([sys.executable, str(SCRIPT), str(table)], capture_output=True, text=True)
    assert run.returncode != 0 and "Missing columns" in run.stderr
