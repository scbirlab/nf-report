#!/usr/bin/env python
"""Read ChEMBL release metadata from a local SQLite database, read-only."""
import argparse
import json
import re
import sqlite3
from contextlib import closing
from datetime import datetime, timezone
from pathlib import Path


RELEASE = re.compile(r"ChEMBL_(?:[0-9]+(?:[._][0-9]+)*|FIXTURE)", re.IGNORECASE)


def describe_database(database):
    
    database = Path(database)
    with database.open("rb") as handle:
        if handle.read(16) != b"SQLite format 3\x00":
            raise ValueError(f"Not an uncompressed SQLite database: {database}")
    
    metadata = database.stat()
    uri = database.resolve().as_uri() + "?mode=ro"
    with closing(sqlite3.connect(uri, uri=True)) as conn:
        rows = conn.execute("SELECT name, creation_date, comments FROM version").fetchall()
    
    releases = [
        row for row in rows 
        if isinstance(row[0], str) and RELEASE.fullmatch(row[0])
    ]

    if len(releases) != 1:
        raise ValueError(f"Expected exactly one ChEMBL release in version table; found {releases!r}")
    
    release, created, comments = releases[0]
    return {
        "chembl_db_version": release,
        "creation_date": created,
        "comments": comments,
        "database_filename": database.name,
        "database_size_bytes": metadata.st_size,
        "database_mtime_ns": metadata.st_mtime_ns,
        "database_mtime_utc": datetime.fromtimestamp(metadata.st_mtime, timezone.utc).isoformat(),
        "synthetic_fixture": release.upper() == "CHEMBL_FIXTURE",
        "version_source": "sqlite:version.name",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("database", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    try:
        info = describe_database(args.database)
    except (OSError, ValueError, sqlite3.Error) as exc:
        parser.exit(1, f"Cannot read ChEMBL database metadata: {exc}\n")
    args.output.write_text(
        json.dumps(info, indent=2) + "\n", 
        encoding="utf-8",
    )
    print(info["chembl_db_version"])


if __name__ == "__main__":
    main()
