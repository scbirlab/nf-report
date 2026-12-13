#!/usr/bin/env python3
"""Build a minimal synthetic ChEMBL SQLite DB for the SQL integration tests.

Only the accessions/taxon and optional sequences used for live UniProt lookup
are real. Target IDs, compound IDs, assays, mechanisms and annotations are
invented test records. This is not a ChEMBL release and must not be used for
biological inference.
"""
import argparse
import re
import sqlite3
import subprocess
from contextlib import closing
from pathlib import Path
from tempfile import TemporaryDirectory


SCHEMA = """
CREATE TABLE version (name TEXT PRIMARY KEY, creation_date TEXT, comments TEXT);
CREATE TABLE target_type (target_type TEXT PRIMARY KEY, parent_type TEXT);
CREATE TABLE target_dictionary (
    tid INTEGER PRIMARY KEY, tax_id INTEGER, organism TEXT,
    species_group_flag INTEGER, chembl_id TEXT UNIQUE, pref_name TEXT,
    target_type TEXT REFERENCES target_type(target_type)
);
CREATE TABLE component_sequences (
    component_id INTEGER PRIMARY KEY, accession TEXT, tax_id INTEGER,
    organism TEXT, sequence TEXT
);
CREATE TABLE target_components (
    tid INTEGER REFERENCES target_dictionary(tid),
    component_id INTEGER REFERENCES component_sequences(component_id),
    homologue INTEGER, PRIMARY KEY (tid, component_id)
);
CREATE TABLE component_synonyms (
    component_id INTEGER REFERENCES component_sequences(component_id),
    component_synonym TEXT, syn_type TEXT
);
CREATE TABLE go_classification (go_id TEXT PRIMARY KEY, pref_name TEXT, aspect TEXT);
CREATE TABLE component_go (
    component_id INTEGER REFERENCES component_sequences(component_id),
    go_id TEXT REFERENCES go_classification(go_id)
);
CREATE TABLE organism_class (tax_id INTEGER, l1 TEXT, l2 TEXT, l3 TEXT);
CREATE TABLE molecule_dictionary (
    molregno INTEGER PRIMARY KEY, chembl_id TEXT UNIQUE, pref_name TEXT,
    oral INTEGER, topical INTEGER, parenteral INTEGER, orphan INTEGER,
    natural_product INTEGER, chemical_probe INTEGER, black_box_warning INTEGER,
    max_phase REAL
);
CREATE TABLE compound_structures (
    molregno INTEGER PRIMARY KEY REFERENCES molecule_dictionary(molregno),
    canonical_smiles TEXT, standard_inchi_key TEXT
);
CREATE TABLE molecule_hierarchy (
    molregno INTEGER PRIMARY KEY REFERENCES molecule_dictionary(molregno),
    parent_molregno INTEGER REFERENCES molecule_dictionary(molregno)
);
CREATE TABLE drug_mechanism (
    mec_id INTEGER PRIMARY KEY, tid INTEGER REFERENCES target_dictionary(tid),
    molregno INTEGER REFERENCES molecule_dictionary(molregno),
    direct_interaction INTEGER, molecular_mechanism INTEGER,
    action_type TEXT, mechanism_of_action TEXT, disease_efficacy INTEGER
);
CREATE TABLE cell_dictionary (cell_id INTEGER PRIMARY KEY);
CREATE TABLE assays (
    assay_id INTEGER PRIMARY KEY, chembl_id TEXT UNIQUE,
    tid INTEGER REFERENCES target_dictionary(tid), assay_type TEXT,
    confidence_score INTEGER, cell_id INTEGER REFERENCES cell_dictionary(cell_id),
    assay_cell_type TEXT
);
CREATE TABLE activities (
    activity_id INTEGER PRIMARY KEY, assay_id INTEGER REFERENCES assays(assay_id),
    molregno INTEGER REFERENCES molecule_dictionary(molregno),
    pchembl_value REAL, potential_duplicate INTEGER,
    standard_type TEXT, standard_value REAL, standard_units TEXT
);
CREATE TABLE drug_indication (
    molregno INTEGER REFERENCES molecule_dictionary(molregno), max_phase_for_ind REAL
);
CREATE TABLE target_relations (
    tid INTEGER REFERENCES target_dictionary(tid),
    related_tid INTEGER REFERENCES target_dictionary(tid), relationship TEXT
);
"""

DATA = """
INSERT INTO version VALUES ('ChEMBL_FIXTURE', '2000-01-01', 'Synthetic CI fixture, not a ChEMBL release');
INSERT INTO target_type VALUES
    ('SINGLE PROTEIN', 'PROTEIN'), ('PROTEIN COMPLEX', 'PROTEIN'),
    ('CELL-LINE', 'NON-MOLECULAR');
INSERT INTO target_dictionary VALUES
    (1, 83332, 'Mycobacterium tuberculosis H37Rv', 0, 'CHEMBL900000001', 'Fixture single A', 'SINGLE PROTEIN'),
    (2, 83332, 'Mycobacterium tuberculosis H37Rv', 0, 'CHEMBL900000002', 'Fixture single B', 'SINGLE PROTEIN'),
    (3, 83332, 'Mycobacterium tuberculosis H37Rv', 0, 'CHEMBL900000003', 'Fixture complex AB', 'PROTEIN COMPLEX'),
    (4, 9606, 'Homo sapiens', 0, 'CHEMBL900000004', 'Fixture cell line', 'CELL-LINE');
-- Real reviewed H37Rv accessions for the live UniProt/DIAMOND test.
-- The live smoke test fills the sequence fields from UniProt at fixture creation.
INSERT INTO component_sequences VALUES
    (1, 'P9WQK7', 83332, 'Mycobacterium tuberculosis H37Rv', NULL),
    (2, 'P9WGG3', 83332, 'Mycobacterium tuberculosis H37Rv', NULL);
INSERT INTO target_components VALUES (1, 1, 0), (2, 2, 0), (3, 1, 0), (3, 2, 0);
INSERT INTO component_synonyms VALUES
    (1, 'fixtureA', 'GENE_SYMBOL'), (1, 'fixtureAliasA', 'GENE_SYMBOL'),
    (1, '1.1.1.1', 'EC_NUMBER'), (2, 'fixtureB', 'GENE_SYMBOL');
INSERT INTO go_classification VALUES
    ('GO:9000001', 'Fixture process', 'P'), ('GO:9000002', 'Fixture function', 'F');
INSERT INTO component_go VALUES (1, 'GO:9000001'), (1, 'GO:9000002');
INSERT INTO organism_class VALUES
    (83332, 'Bacteria', 'Actinobacteria', 'Mycobacteriaceae'),
    (9606, 'Eukaryotes', 'Mammalia', 'Hominidae');
INSERT INTO molecule_dictionary VALUES
    (1, 'CHEMBL900000011', 'Fixture molecule', 1, 0, 0, 0, 0, 0, 0, 2),
    (2, 'CHEMBL900000012', 'Fixture parent', 1, 0, 0, 0, 0, 0, 0, 2),
    (3, 'CHEMBL900000013', 'Fixture mechanism-only molecule', 0, 0, 0, 0, 0, 0, 0, 1);
INSERT INTO compound_structures VALUES
    (1, 'CCO', 'LFQSCWFLJHTTHZ-UHFFFAOYSA-N'),
    (2, 'CCO', 'LFQSCWFLJHTTHZ-UHFFFAOYSA-N'),
    (3, 'CC', 'OTMSDBZUPAUEDD-UHFFFAOYSA-N');
INSERT INTO molecule_hierarchy VALUES (1, 2), (2, 2), (3, 3);
INSERT INTO drug_mechanism VALUES
    (1, 3, 1, 1, 1, 'INHIBITOR', 'Fixture complex inhibition', 1),
    (2, 2, 3, 1, 1, 'ANTAGONIST', 'Fixture mechanism only', 1),
    (3, 1, 1, 0, 1, 'INHIBITOR', 'Fixture indirect mechanism (excluded)', 0);
INSERT INTO cell_dictionary VALUES (1);
INSERT INTO assays VALUES
    (1, 'CHEMBL900000021', 1, 'B', 9, NULL, NULL),
    (2, 'CHEMBL900000022', 3, 'F', 8, NULL, NULL),
    (3, 'CHEMBL900000023', 4, 'T', 0, 1, 'HCT116');
INSERT INTO activities VALUES
    (1, 1, 1, 7.0, 0, 'Ki', 100, 'nM'),
    (2, 1, 1, 9.0, 1, 'Ki', 1, 'nM'),
    (3, 2, 1, 6.0, 0, 'IC50', 1000, 'nM'),
    (4, 3, 1, 5.0, 0, 'CC50', 10000, 'nM');
INSERT INTO drug_indication VALUES (1, 2);
INSERT INTO target_relations VALUES (3, 1, 'SUPERSET OF'), (3, 2, 'SUPERSET OF');
"""


def fetch_sequence(accession: str) -> str:
    fasta = subprocess.check_output([
        "curl", "--fail", "--silent", "--show-error", "--location",
        "--retry", "5", "--retry-all-errors", "--connect-timeout", "20",
        "--max-time", "120",
        f"https://rest.uniprot.org/uniprotkb/{accession}.fasta",
    ], text=True)
    lines = fasta.splitlines()
    sequence = "".join(lines[1:]).upper()
    if (not lines or not lines[0].startswith((f">sp|{accession}|", f">tr|{accession}|"))
            or not re.fullmatch(r"[ACDEFGHIKLMNPQRSTVWYBXZJUO]+", sequence)):
        raise ValueError(f"Invalid UniProt FASTA for {accession}")
    return sequence


def create_fixture(destination: Path, fetch_sequences: bool = False) -> None:
    destination.parent.mkdir(parents=True, exist_ok=True)
    # Build atomically so a failed generation cannot leave a partial database.
    with TemporaryDirectory(dir=destination.parent) as tmp:
        db = Path(tmp) / destination.name
        with closing(sqlite3.connect(db)) as conn, conn:
            conn.execute('PRAGMA foreign_keys = ON')
            conn.executescript(SCHEMA)
            conn.executescript(DATA)
            if fetch_sequences:
                accessions = conn.execute(
                    "SELECT DISTINCT accession FROM component_sequences"
                ).fetchall()
                conn.executemany(
                    "UPDATE component_sequences SET sequence = ? WHERE accession = ?",
                    [(fetch_sequence(a), a) for (a,) in accessions],
                )
                assert not conn.execute(
                    "SELECT 1 FROM component_sequences WHERE sequence IS NULL OR sequence = ''"
                ).fetchall()
            assert conn.execute('PRAGMA integrity_check').fetchone() == ('ok',)
            assert not conn.execute('PRAGMA foreign_key_check').fetchall()
        db.replace(destination)


def check_schema(fixture: Path, release: Path) -> None:
    """Check that a real release contains every column used by the fixture."""
    def columns(conn, table):
        # The identifiers originate from the fixed fixture schema, not user input.
        return {row[1].lower() for row in conn.execute(f"PRAGMA table_info({table})")}

    with closing(sqlite3.connect(fixture.resolve().as_uri() + '?mode=ro', uri=True)) as expected, \
         closing(sqlite3.connect(release.resolve().as_uri() + '?mode=ro', uri=True)) as actual:
        tables = [row[0] for row in expected.execute(
            "SELECT name FROM sqlite_master WHERE type = 'table' AND name NOT LIKE 'sqlite_%'"
        )]
        missing = {table: sorted(columns(expected, table) - columns(actual, table))
                   for table in tables}
        missing = {table: cols for table, cols in missing.items() if cols}
        if missing:
            raise ValueError(f"ChEMBL release schema missing fixture columns: {missing}")
    print(f"Schema check passed: {release}")


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('destination', type=Path)
    parser.add_argument('--check-against', type=Path, help='check fixture columns against a real release')
    parser.add_argument('--fetch-sequences', action='store_true',
                        help='populate real UniProt sequences for the live orthology smoke test')
    args = parser.parse_args()
    if args.check_against and (
        args.destination.resolve() == args.check_against.resolve()
        or (args.destination.exists() and args.check_against.exists()
            and args.destination.samefile(args.check_against))
    ):
        parser.error('fixture destination must not be the real database')
    create_fixture(args.destination, fetch_sequences=args.fetch_sequences)
    if args.check_against:
        check_schema(args.destination, args.check_against)
