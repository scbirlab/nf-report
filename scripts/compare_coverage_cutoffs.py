#!/usr/bin/env python
"""Compare the coverage cutoff that `find_coverage_cutoff` infers from different hit populations.

Removing the old five-hit cap changes the population of coverage values the Gaussian mixture is fitted
to (weaker, partial and domain-level hits are now included), which can shift the inferred cutoff and so the
stringency of everything downstream. This script fits the pipeline's own cutoff function (extracted verbatim
from modules/orthology.nf) to several populations of the ranked hit tables and reports, for each cutoff,
how many hits would pass it.

Usage:
    python scripts/compare_coverage_cutoffs.py outputs/blast-results/*-hits-ranked.tsv.gz [--min-identity 0.35]

Populations: all hits; forward_rank <= 50; forward_rank <= 5; best hits; restricted RBH.
Each is evaluated with two coverage metrics, so the effects can be separated:
  new     coordinate-based coverage (what the pipeline now uses)
  legacy  alignment_length / target_length (the old, gapped definition), reconstructed on the SAME alignments
Comparing "legacy" with "new" on one population isolates the effect of correcting coverage. Comparing populations under
"new" isolates the effect of removing the hit limit. `forward_rank <= 5` only approximates a real five-hit run (a cap also
changes DIAMOND's heuristics): for that, run the pipeline with `--diamond_max_hits 5` and apply this script to it. The
combined effect of old vs new pipeline needs a run of the old pipeline. Runtime and memory are not measured here: use
`nextflow run ... -with-trace -with-report`.
Selection mirrors filter_target_list: strictly greater than the cutoff and --min-identity. Defaults for both are read
from nextflow.config so they cannot drift from the pipeline.
"""

import argparse
import re
import sys
import textwrap
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.signal import argrelextrema
from sklearn.mixture import GaussianMixture

ROOT = Path(__file__).resolve().parent.parent
ORTHOLOGY_NF = ROOT / "modules" / "orthology.nf"
NEXTFLOW_CONFIG = ROOT / "nextflow.config"
REQUIRED = [
    "target_ortholog_coverage",
    "target_ortholog_identity",
    "alignment_length",
    "target_length",
    "forward_rank",
    "is_best_hit",
    "is_restricted_rbh",
]


def config_default(name):
    # numeric default of a pipeline parameter, read from nextflow.config
    match = re.search(rf"^\s*{name}\s*=\s*([0-9.eE+-]+)", NEXTFLOW_CONFIG.read_text(), re.M)
    if match is None:
        sys.exit(f"Could not find parameter {name} in {NEXTFLOW_CONFIG}")
    return float(match.group(1))


def load_find_coverage_nadir(fallback):
    text = ORTHOLOGY_NF.read_text()
    match = re.search(r"\n    def find_coverage_nadir\(.*?\n(?=    df = pd\.read_csv)", text, re.S)
    if match is None:
        sys.exit(f"Could not find find_coverage_nadir in {ORTHOLOGY_NF}")
    namespace = {
        "np": np,
        "pd": pd,
        "GaussianMixture": GaussianMixture,
        "argrelextrema": argrelextrema,
        "print_err": lambda *args, **kwargs: print(*args, file=sys.stderr, **kwargs),
        "COVERAGE_CUTOFF_FALLBACK": fallback,
    }
    exec(textwrap.dedent(match.group(0)), namespace)
    return namespace["find_coverage_nadir"]


def compare(df, min_identity=None, fallback=None):
    min_identity = config_default("min_identity") if min_identity is None else min_identity
    fallback = config_default("coverage_cutoff_fallback") if fallback is None else fallback
    find_coverage_nadir = load_find_coverage_nadir(fallback)
    missing = [column for column in REQUIRED if column not in df.columns]
    if missing:
        raise ValueError(f"Missing columns (use the *-hits-ranked tables): {missing}")
    metrics = {
        "new": df["target_ortholog_coverage"],
        "legacy": df["alignment_length"] / df["target_length"],
    }
    populations = {
        "all hits": pd.Series(True, index=df.index),
        "forward_rank <= 50": df["forward_rank"] <= 50,
        "forward_rank <= 5": df["forward_rank"] <= 5,
        "best hits": df["is_best_hit"].fillna(False).astype(bool),
        "restricted RBH": df["is_restricted_rbh"].fillna(False).astype(bool),
    }
    identity_ok = df["target_ortholog_identity"] > min_identity
    rows = []
    for metric, coverage in metrics.items():
        for name, mask in populations.items():
            values = coverage[mask].to_numpy(dtype=float)
            _, (cutoff, _), method = find_coverage_nadir(values)
            rows.append({
                "population": name,
                "coverage_metric": metric,
                "n_hits": int(mask.sum()),
                "median_coverage": float(np.median(values)) if len(values) else np.nan,
                "cutoff": float(cutoff),
                "cutoff_method": method,
                # hits passing this row's cutoff, measured with the same coverage metric
                "all_hits_passing": int(((coverage > cutoff) & identity_ok & populations["all hits"]).sum()),
                "best_hits_passing": int(((coverage > cutoff) & identity_ok & populations["best hits"]).sum()),
            })
    return pd.DataFrame(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("tables", nargs="+", help="*-hits-ranked.tsv.gz tables")
    parser.add_argument("--min-identity", type=float, default=None, help="default: min_identity in nextflow.config")
    parser.add_argument(
        "--fallback", type=float, default=None,
        help="cutoff used if none can be inferred (default: coverage_cutoff_fallback in nextflow.config)",
    )
    args = parser.parse_args()
    df = pd.concat((pd.read_csv(path, sep="\t") for path in args.tables), ignore_index=True)
    print(f"{len(args.tables)} tables, {len(df)} rows", file=sys.stderr)
    compare(df, args.min_identity, args.fallback).to_csv(sys.stdout, sep="\t", index=False)


if __name__ == "__main__":
    main()
