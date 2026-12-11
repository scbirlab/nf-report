#!/usr/bin/env python

import argparse
import csv
import hashlib
import itertools
import json
import re
from pathlib import Path

import yaml


IDENTIFIER = re.compile(r"^[a-z][a-z0-9_]*$")

REDUCERS = {
    "max",
    "min",
    "avg",
    "median",
}

# The current biological execution backend.
PATH = [
    "molecule_parent",
    "has_form",
    "molecule",
    "interacts",
    "target",
    "contains",
    "target_protein",
    "aligns",
    "ortholog",
    "belongs_to",
    "ortholog_taxon",
]

SOURCES = {
    "molecule_parent",
    "molecule",
    "target",
    "target_protein",
}

SINKS = {
    "ortholog",
    "ortholog_taxon",
}


def canonical(value):

    return json.dumps(
        value,
        sort_keys=True,
        separators=(",", ":"),
    )


def digest(value):

    return hashlib.sha256(
        canonical(value).encode()
    ).hexdigest()


def stable_id(prefix, value):

    return f"{prefix}_{digest(value)[:20]}"


def validate_identifier(value):

    if (
        not isinstance(value, str)
        or not IDENTIFIER.fullmatch(value)
        or "__" in value
    ):
        raise ValueError(f"Invalid identifier: {value}")

    return value


def validate_expression(value):

    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"Invalid SQL expression: {value}")

    return value.strip()


def normalise_feature(definition):

    unknown = set(definition) - {
        "value",
        "reduce",
        "select_by",
    }

    if unknown:
        raise ValueError(f"Unknown feature fields: {unknown}")

    if "select_by" in definition:

        if "reduce" in definition:
            raise ValueError(
                "select_by and reduce are mutually exclusive"
            )

        return {
            "value": validate_expression(
                definition["value"]
            ),
            "select_by": validate_expression(
                definition["select_by"]
            ),
        }

    reduce = definition["reduce"]

    if reduce == "count":

        if "value" in definition:
            raise ValueError(
                "Endpoint count does not require a value"
            )

        return {
            "reduce": ["presence", "sum"],
        }

    if isinstance(reduce, str):
        reduce = [reduce, reduce]

    if not isinstance(reduce, list) or len(reduce) != 2:
        raise ValueError(
            "Expected one reducer or two successive reducers"
        )

    if not set(reduce) <= REDUCERS:
        raise ValueError(f"Unsupported reducers: {reduce}")

    # Initially retain a simple, duplication-invariant
    # reduction at ortholog resolution.
    if reduce[0] not in {"max", "min"}:
        raise ValueError(
            "The first reduction must be max or min"
        )

    return {
        "value": validate_expression(
            definition["value"]
        ),
        "reduce": reduce,
    }


def validate_spec(spec):

    if spec.get("version") != 1:
        raise ValueError("Unsupported specification version")

    graph = spec["metapath"]

    path = graph["path"]
    keys = graph["keys"]

    if path != PATH:
        raise ValueError(
            "This execution backend supports only "
            "the standard molecule-to-ortholog_taxon path"
        )

    nodes = path[::2]

    if set(keys) != set(nodes):
        raise ValueError(
            "Every metanode must have an identifier"
        )

    for node in nodes:

        if (
            not isinstance(keys[node], list)
            or not keys[node]
            or len(keys[node]) != len(set(keys[node]))
        ):
            raise ValueError(f"Invalid key: {node}")

        for column in keys[node]:
            validate_identifier(column)

    if not set(keys["ortholog_taxon"]) <= set(keys["ortholog"]):
        raise ValueError(
            "Ortholog keys must contain the taxon key"
        )

    sources = {
        path[0],
        *graph.get("sources", []),
    }

    sinks = {
        path[-1],
        *graph.get("sinks", []),
    }

    if not sources <= SOURCES:
        raise ValueError(
            f"Unsupported sources: {sources - SOURCES}"
        )

    if not sinks <= SINKS:
        raise ValueError(
            f"Unsupported sinks: {sinks - SINKS}"
        )

    # Predicates and features must be evaluable before
    # the intermediate ortholog reduction.
    available = set(
        path[:path.index("ortholog") + 1]
    )

    predicates = {}

    for owner, groups in spec.get("predicates", {}).items():

        if owner not in available:
            raise ValueError(
                f"Unsupported predicate scope: {owner}"
            )

        for group, alternatives in groups.items():

            validate_identifier(group)

            if group in predicates:
                raise ValueError(
                    f"Repeated predicate group: {group}"
                )

            if not alternatives:
                raise ValueError(
                    f"Empty predicate group: {group}"
                )

            predicates[group] = {
                "owner": owner,
                "alternatives": {
                    validate_identifier(name):
                    validate_expression(expression)
                    for name, expression in alternatives.items()
                },
            }

    features = {}

    for owner, definitions in spec["features"].items():

        if owner not in available:
            raise ValueError(
                f"Unsupported feature scope: {owner}"
            )

        for name, definition in definitions.items():

            validate_identifier(name)

            if name in features:
                raise ValueError(
                    f"Repeated feature name: {name}"
                )

            features[name] = {
                "owner": owner,
                **normalise_feature(definition),
            }

    if not features:
        raise ValueError("No feature functions specified")

    refinements = spec.get("refinements", {})

    if not isinstance(
        refinements.get("singles", True),
        bool,
    ):
        raise ValueError("singles must be Boolean")

    for cross in refinements.get("crosses", []):

        if (
            not isinstance(cross, list)
            or len(cross) < 2
            or len(cross) != len(set(cross))
            or not set(cross) <= set(predicates)
        ):
            raise ValueError(
                f"Invalid predicate cross: {cross}"
            )

    for exclusion in refinements.get("exclusions", []):

        if not isinstance(exclusion, dict) or not exclusion:
            raise ValueError(
                "Exclusions must be non-empty mappings"
            )

        for group, alternative in exclusion.items():

            if (
                group not in predicates
                or alternative not in
                predicates[group]["alternatives"]
            ):
                raise ValueError(
                    f"Unknown exclusion: {group}.{alternative}"
                )

    return (
        path,
        keys,
        sorted(sources, key=path.index),
        sorted(sinks, key=path.index),
        predicates,
        features,
    )


def expand_refinements(predicates, rules):

    combinations = {}

    def add(refinement):

        combinations[canonical(refinement)] = refinement

    def cross(groups):

        groups = sorted(groups)

        if not set(groups) <= set(predicates):
            return

        alternatives = [
            sorted(predicates[group]["alternatives"])
            for group in groups
        ]

        for values in itertools.product(*alternatives):

            add(dict(zip(groups, values)))

    # Always retain the unrestricted metapath.
    add({})

    if rules.get("singles", True):

        for group in sorted(predicates):
            cross([group])

    for groups in rules.get("crosses", []):
        cross(groups)

    retained = []
    excluded = []

    for refinement in combinations.values():

        exclusion = next(
            (
                rule
                for rule in rules.get("exclusions", [])
                if rule.items() <= refinement.items()
            ),
            None,
        )

        if exclusion is None:

            retained.append(refinement)

        else:

            excluded.append({
                "refinement": refinement,
                "exclusion": exclusion,
            })

    return retained, excluded


def compile_metapaths(path, predicates, refinements):

    metapaths = []

    for refinement in refinements:

        expressions = [
            predicates[group]["alternatives"][alternative]
            for group, alternative in sorted(
                refinement.items()
            )
        ]

        predicate = (
            " AND ".join(
                f"({expression})"
                for expression in expressions
            )
            or "TRUE"
        )

        suffix = (
            "__".join(
                f"{group}_{alternative}"
                for group, alternative in sorted(
                    refinement.items()
                )
            )
            or "all"
        )

        definition = {
            "path": path,
            "refinement": refinement,
            "predicate": predicate,
        }

        metapaths.append({
            **definition,
            "metapath_id": stable_id("mp", definition),
            "suffix": suffix,
        })

    # Derive subsumption by set inclusion only.
    # Do not attempt to infer implications between
    # arbitrary SQL expressions.
    for metapath in metapaths:

        own = metapath["refinement"].items()

        metapath["subsumed_by"] = sorted(
            other["metapath_id"]
            for other in metapaths
            if other["refinement"].items() < own
        )

    return metapaths


def compile_features(metapaths, definitions):

    features = []
    names = set()

    for metapath in metapaths:

        for base_name, definition in sorted(
            definitions.items()
        ):

            name = (
                f"{base_name}__{metapath['suffix']}"
            )

            if name in names:
                raise ValueError(
                    f"Generated duplicate feature: {name}"
                )

            names.add(name)

            feature = {
                **definition,
                "name": name,
                "base_name": base_name,
                "metapath_id": metapath["metapath_id"],
            }

            features.append({
                **feature,
                "feature_id": stable_id(
                    "feature",
                    feature,
                ),
            })

    return features


def compile_spec(spec):

    (
        path,
        keys,
        sources,
        sinks,
        predicates,
        features,
    ) = validate_spec(spec)

    outputs = []
    excluded = []

    rules = spec.get("refinements", {})

    for source in sources:

        for sink in sinks:

            start = path.index(source)
            stop = path.index(sink)

            if start >= stop:
                continue

            subpath = path[start:stop + 1]

            active_predicates = {
                group: definition
                for group, definition in predicates.items()
                if definition["owner"] in subpath
            }

            active_features = {
                name: definition
                for name, definition in features.items()
                if definition["owner"] in subpath
            }

            refinements, removed = expand_refinements(
                active_predicates,
                rules,
            )

            metapaths = compile_metapaths(
                subpath,
                active_predicates,
                refinements,
            )

            generated = compile_features(
                metapaths,
                active_features,
            )

            if not generated:
                raise ValueError(
                    f"No features for {source} -> {sink}"
                )

            outputs.append({
                "source": source,
                "sink": sink,
                "table": f"{source}_to_{sink}",
                "path": subpath,
                "key": list(dict.fromkeys([
                    *keys[source],
                    *keys[sink],
                ])),
                "metapaths": metapaths,
                "features": generated,
            })

            excluded.extend({
                "source": source,
                "sink": sink,
                **row,
            } for row in removed)

    return {
        "version": spec["version"],
        "specification_digest": digest(spec),
        "path": path,
        "keys": keys,
        "sources": sources,
        "sinks": sinks,
        "outputs": outputs,
        "excluded_metapaths": excluded,
        "summary": {
            row["table"]: {
                "n_metapaths": len(row["metapaths"]),
                "n_features": len(row["features"]),
                "n_score_columns": sum(
                    "select_by" in feature
                    for feature in row["features"]
                ),
            }
            for row in outputs
        },
    }


def write_tsv(path, rows, fields):

    with open(path, "w", newline="") as handle:

        writer = csv.DictWriter(
            handle,
            fieldnames=fields,
            delimiter="\t",
            extrasaction="ignore",
        )

        writer.writeheader()

        for row in rows:

            writer.writerow({
                key: (
                    canonical(value)
                    if isinstance(value, (list, dict))
                    else value
                )
                for key, value in row.items()
            })


def write_plan(specification, plan, output):

    output.mkdir(parents=True, exist_ok=True)

    (output / "metapaths.yaml").write_text(
        specification.read_text()
    )

    (output / "metapath-plan.json").write_text(
        json.dumps(plan, indent=2) + "\n"
    )

    metapaths = []
    features = []

    for table in plan["outputs"]:

        metadata = {
            key: table[key]
            for key in ("source", "sink", "table")
        }

        metapaths.extend({
            **metadata,
            **row,
        } for row in table["metapaths"])

        predicates = {
            row["metapath_id"]: row["predicate"]
            for row in table["metapaths"]
        }

        features.extend({
            **metadata,
            **row,
            "predicate": predicates[row["metapath_id"]],
        } for row in table["features"])

    write_tsv(
        output / "metapaths.tsv",
        metapaths,
        [
            "source",
            "sink",
            "table",
            "metapath_id",
            "path",
            "suffix",
            "refinement",
            "predicate",
            "subsumed_by",
        ],
    )

    write_tsv(
        output / "features.tsv",
        features,
        [
            "source",
            "sink",
            "table",
            "feature_id",
            "metapath_id",
            "name",
            "base_name",
            "owner",
            "value",
            "reduce",
            "select_by",
            "predicate",
        ],
    )

    write_tsv(
        output / "excluded-metapaths.tsv",
        plan["excluded_metapaths"],
        [
            "source",
            "sink",
            "refinement",
            "exclusion",
        ],
    )


def main():

    parser = argparse.ArgumentParser()

    parser.add_argument(
        "specification",
        type=Path,
    )

    parser.add_argument(
        "--min-pchembl",
        type=float,
        default=0.,
    )

    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("compiled"),
    )

    args = parser.parse_args()

    spec = yaml.safe_load(
        args.specification.read_text()
    )

    plan = compile_spec(spec)

    plan["parameters"] = {
        "min_pchembl": args.min_pchembl,
    }

    plan["plan_digest"] = digest(plan)

    write_plan(
        args.specification,
        plan,
        args.output_dir,
    )

    print(json.dumps(plan["summary"], indent=2))


if __name__ == "__main__":
    main()