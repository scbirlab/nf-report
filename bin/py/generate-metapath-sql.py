#!/usr/bin/env python

import argparse
import hashlib
import json
import shutil
from pathlib import Path


ROUTE_TIE_COLUMNS = {
    "target_protein": [
        "target_protein_uniprot_id",
        "target_taxon_id",
    ],
    "target": [
        "target_protein_uniprot_id",
        "target_taxon_id",
        "target_protein_component_id",
    ],
    "molecule": [
        "target_chembl_id",
        "target_protein_uniprot_id",
        "target_taxon_id",
        "target_protein_component_id",
    ],
}

ROUTE_TIE_COLUMNS["molecule_parent"] = [
    "molecule_chembl_id",
    *ROUTE_TIE_COLUMNS["molecule"],
]


def identifier(value):
    return '"' + value.replace('"', '""') + '"'


def literal(value):
    return "'" + value.replace("'", "''") + "'"


def columns(names):
    return ", ".join(identifier(name) for name in names)


def ordering(names):
    return ", ".join(
        f"{identifier(name)} ASC NULLS LAST"
        for name in names
    )


def projection(expressions):
    return ",\n    ".join(expressions)


def endpoint_expression(feature, predicate, tie_columns):

    name = identifier(feature["name"])

    if "select_by" in feature:

        value = feature["value"]
        score = feature["select_by"]

        expression = (
            "ARG_MAX("
            "STRUCT_PACK("
            f"value := ({value}), "
            f"score := ({score})"
            "), "
            f"({score}) "
            f"ORDER BY {ordering(tie_columns)}"
            ")"
        )

    elif feature["reduce"][0] == "presence":

        # NULL means no qualifying path was observed.
        expression = "MAX(1::BIGINT)"

    else:

        reducer = feature["reduce"][0].upper()
        value = feature["value"]

        expression = f"{reducer}(({value}))"

    return (
        f"{expression} "
        f"FILTER (WHERE {predicate}) "
        f"AS {name}"
    )


def taxon_expression(feature, endpoint_tie_columns):

    name = identifier(feature["name"])

    if "select_by" in feature:

        return (
            f"ARG_MAX("
            f"{name}, "
            f"STRUCT_EXTRACT({name}, 'score') "
            f"ORDER BY {ordering(endpoint_tie_columns)}"
            f") AS {name}"
        )

    reducer = feature["reduce"][1].upper()

    if feature["reduce"][0] == "presence":

        # Preserve NULL for an all-null population.
        return f"SUM({name})::BIGINT AS {name}"

    return f"{reducer}({name}) AS {name}"


def export_expressions(features):

    expressions = []

    for feature in features:

        name = identifier(feature["name"])

        if "select_by" in feature:

            score_name = identifier(
                feature["name"] + "__score"
            )

            expressions.extend([
                f"STRUCT_EXTRACT({name}, 'value') "
                f"AS {name}",

                f"STRUCT_EXTRACT({name}, 'score') "
                f"AS {score_name}",
            ])

        else:

            expressions.append(name)

    return expressions


def copy_parquet(relation, keys, features, filename):

    expressions = [
        *map(identifier, keys),
        *export_expressions(features),
    ]

    return f"""
COPY (

    SELECT
        {projection(expressions)}

    FROM {identifier(relation)}

) TO {literal(filename)} (
    FORMAT PARQUET,
    COMPRESSION ZSTD
);
"""


def generate_source_sql(
    plan,
    source,
    bucket=None,
):

    where = ""

    if bucket is not None:

        if source not in {"molecule", "molecule_parent"}:
            raise ValueError("Only molecular sources have physical buckets")

        where = f"WHERE molecule_bucket = {bucket}"

    def output_file(sink):

        table = f"{source}_to_{sink}"

        if bucket is None:
            return f"features/{table}.parquet"

        return f"{table}.part-{bucket:04d}.parquet"

    outputs = {
        row["sink"]: row
        for row in plan["outputs"]
        if row["source"] == source
    }

    taxon_output = outputs["ortholog_taxon"]
    endpoint_output = outputs.get("ortholog")

    features = taxon_output["features"]

    if endpoint_output is not None:

        expected = [
            feature["name"]
            for feature in features
        ]

        actual = [
            feature["name"]
            for feature in endpoint_output["features"]
        ]

        if expected != actual:

            raise ValueError(
                "The current backend requires the same "
                "feature definitions at both resolutions"
            )

    predicates = {
        row["metapath_id"]: row["predicate"]
        for row in taxon_output["metapaths"]
    }

    endpoint_keys = list(dict.fromkeys([
        *plan["keys"][source],
        *plan["keys"]["ortholog"],
    ]))

    taxon_keys = taxon_output["key"]

    endpoint_tie_columns = [
        column
        for column in endpoint_keys
        if column not in taxon_keys
    ]

    endpoint_table = f"{source}_endpoints"
    taxon_table = f"{source}_taxa"

    endpoint_expressions = [
        *map(identifier, endpoint_keys),
        *[
            endpoint_expression(
                feature,
                predicates[feature["metapath_id"]],
                ROUTE_TIE_COLUMNS[source],
            )
            for feature in features
        ],
    ]

    taxon_expressions = [
        *map(identifier, taxon_keys),
        *[
            taxon_expression(
                feature,
                endpoint_tie_columns,
            )
            for feature in features
        ],
    ]

    statements = [

        f"""
-- Generated by generate-metapath-sql.py
-- Source: {source}
-- Specification: {plan["specification_digest"]}
-- Plan: {plan.get("plan_digest", "unspecified")}
""",

        f"""
CREATE TEMP TABLE {identifier(endpoint_table)} AS

SELECT
    {projection(endpoint_expressions)}

FROM {identifier(source + "_routes")}

{where}

GROUP BY {columns(endpoint_keys)};
""",

    ]

    if endpoint_output is not None:

        statements.append(
            copy_parquet(
                endpoint_table,
                endpoint_keys,
                features,
                output_file("ortholog"),
            )
        )

    statements.append(f"""
CREATE TEMP TABLE {identifier(taxon_table)} AS

SELECT
    {projection(taxon_expressions)}

FROM {identifier(endpoint_table)}

GROUP BY {columns(taxon_keys)};
""")

    statements.append(
        copy_parquet(
            taxon_table,
            taxon_keys,
            features,
            output_file("ortholog_taxon"),
        )
    )

    statements.append(f"""
DROP TABLE {identifier(taxon_table)};
DROP TABLE {identifier(endpoint_table)};
""")

    return "\n".join(statements)


def generate_partitioned_source_sql(
    plan,
    source,
    buckets=32,
):

    if buckets < 1:
        raise ValueError("buckets must be positive")

    if buckets == 1:
        return generate_source_sql(plan, source)

    statements = []

    for bucket in range(buckets):

        statements.append(
            f".print {source}: bucket {bucket + 1}/{buckets}"
        )

        statements.append(
            generate_source_sql(
                plan,
                source,
                bucket=bucket,
            )
        )

    for output in plan["outputs"]:

        if output["source"] != source:
            continue

        table = output["table"]

        files = ", ".join(
            literal(
                f"{table}.part-{bucket:04d}.parquet"
            )
            for bucket in range(buckets)
        )

        statements.append(f"""
COPY (
    SELECT *
    FROM read_parquet([{files}])
)
TO {literal(f"features/{table}.parquet")}
(
    FORMAT PARQUET,
    COMPRESSION ZSTD
);
""")

    return "\n".join(statements)


def generate_sql(
    plan,
    relations,
    molecule_relations,
    setup,
    partition,
    output,
    interactions_enabled=False,
    molecule_buckets=32,
):

    if molecule_buckets < 1:
        raise ValueError("molecule_buckets must be positive")

    output.mkdir(parents=True, exist_ok=True)

    for source, filename in [
        (relations, "relations.sql"),
        (molecule_relations, "molecule-relations.sql"),
        (setup, "setup.sql"),
        (partition, "partition.sql"),
    ]:

        shutil.copyfile(
            source,
            output / filename,
        )

    statements = [
        ".read sql/setup.sql",
        ".read sql/relations.sql",
    ]

    molecular_sources = {
        "molecule",
        "molecule_parent",
    }

    if (
        interactions_enabled
        and molecular_sources.intersection(plan["sources"])
    ):

        statements.extend([
            f"SET VARIABLE molecule_buckets = {molecule_buckets};",
            ".read sql/molecule-relations.sql",
        ])

    for source in (
        "target_protein",
        "target",
        "molecule",
        "molecule_parent",
    ):

        if source not in plan["sources"]:
            continue

        if source in molecular_sources and not interactions_enabled:
            continue

        (output / f"{source}.sql").write_text(
            generate_partitioned_source_sql(
                plan,
                source,
                buckets=molecule_buckets if source in molecular_sources else 1,
            )
        )

        statements.extend([
            f".print Starting {source} aggregation",
            f".read sql/{source}.sql",
            f".print Finished {source} aggregation",
        ])

    statements.append(
        ".read sql/partition.sql"
    )

    (output / "run.sql").write_text(
        "\n".join(statements) + "\n"
    )

    (output / "plan-digest.txt").write_text(
        plan.get("plan_digest", "") + "\n"
    )

    sql_digest = hashlib.sha256()

    for path in sorted(output.glob("*.sql")):

        sql_digest.update(
            path.name.encode() + b"\0"
        )

        sql_digest.update(
            path.read_bytes() + b"\0"
        )

    (output / "sql-digest.txt").write_text(
        sql_digest.hexdigest() + "\n"
    )


def main():

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "plan",
        type=Path,
    )

    parser.add_argument(
        "--relations",
        type=Path,
        required=True,
    )

    parser.add_argument(
        "--molecule-relations",
        type=Path,
        required=True,
    )

    parser.add_argument(
        "--setup",
        type=Path,
        required=True,
    )

    parser.add_argument(
        "--partition",
        type=Path,
        required=True,
    )

    parser.add_argument(
        "--interactions",
        action="store_true",
    )

    parser.add_argument(
        "--molecule-buckets",
        type=int,
        default=32,
    )

    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("sql"),
    )

    args = parser.parse_args()

    plan = json.loads(args.plan.read_text())

    generate_sql(
        plan,
        args.relations,
        args.molecule_relations,
        args.setup,
        args.partition,
        args.output_dir,
        interactions_enabled=args.interactions,
        molecule_buckets=args.molecule_buckets,
    )


if __name__ == "__main__":
    main()
