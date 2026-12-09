"""Tests for local ChEMBL metadata."""
import importlib.util
import json
import sqlite3
import subprocess
import sys
from contextlib import closing
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / 'bin' / 'py' / 'chembl-provenance.py'
FIXTURE = ROOT / 'test' / 'create_chembl_fixture.py'


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture
def database(tmp_path):
    path = tmp_path / 'latest.db'
    load_module('fixture_builder', FIXTURE).create_fixture(path)
    return path


def test_release_from_database_not_filename(database, tmp_path):
    with closing(sqlite3.connect(database)) as conn, conn:
        conn.execute("UPDATE version SET name = 'ChEMBL_37' WHERE name = 'ChEMBL_FIXTURE'")
        conn.execute("INSERT INTO version VALUES ('Other resource', '2026-01-01', NULL)")
    before = database.stat()
    output = tmp_path / 'chembl_version.json'
    result = subprocess.run([sys.executable, str(SCRIPT), str(database), str(output)],
                            check=True, capture_output=True, text=True)
    info = json.loads(output.read_text())
    assert result.stdout.strip() == info['chembl_db_version'] == 'ChEMBL_37'
    assert info['database_filename'] == 'latest.db'
    assert info['database_size_bytes'] == before.st_size
    assert info['database_mtime_ns'] == before.st_mtime_ns
    assert database.stat().st_mtime_ns == before.st_mtime_ns
    assert not info['synthetic_fixture']


def test_fixture_is_explicitly_labelled(database):
    info = load_module('chembl_provenance', SCRIPT).describe_database(database)
    assert info['chembl_db_version'] == 'ChEMBL_FIXTURE'
    assert info['synthetic_fixture']


def test_rejects_non_sqlite(tmp_path):
    path = tmp_path / 'chembl.db.gz'
    path.write_bytes(b'not a sqlite database')
    with pytest.raises(ValueError, match='uncompressed SQLite'):
        load_module('chembl_provenance', SCRIPT).describe_database(path)


def test_rejects_missing_release(database):
    with closing(sqlite3.connect(database)) as conn, conn:
        conn.execute('DELETE FROM version')
    with pytest.raises(ValueError, match='exactly one ChEMBL release'):
        load_module('chembl_provenance', SCRIPT).describe_database(database)


def test_fixture_schema_check(database, tmp_path):
    builder = load_module('fixture_builder', FIXTURE)
    release = tmp_path / 'release.db'
    builder.create_fixture(release)
    builder.check_schema(database, release)
    with closing(sqlite3.connect(release)) as conn, conn:
        conn.execute('ALTER TABLE activities RENAME COLUMN pchembl_value TO changed_name')
    with pytest.raises(ValueError, match='pchembl_value'):
        builder.check_schema(database, release)
