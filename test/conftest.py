"""Shared helpers."""

import importlib.util
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
BIN_PY = ROOT / "bin" / "py"

# bin/py is what Nextflow runs with, so it is also what the scripts' own imports (scattergrid.defaults) expect
sys.path.insert(0, str(BIN_PY))


def load_module(filename: str):
    """Import bin/py/<filename> (hyphenated names cannot be imported normally)."""
    name = filename.removesuffix(".py").replace("-", "_")
    spec = importlib.util.spec_from_file_location(name, BIN_PY / filename)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="session")
def rank_hits_module():
    pytest.importorskip("carabiner")
    return load_module("rank-hits.py")


@pytest.fixture(scope="session")
def coverage_cutoff_module():
    for package in ("carabiner", "sklearn", "scipy"):
        pytest.importorskip(package)
    import coverage_cutoff
    return coverage_cutoff
