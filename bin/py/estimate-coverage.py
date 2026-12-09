#!/usr/bin/env python
"""Estimate an empirical target coverage cutoff and plot diagnostics."""
from collections.abc import Mapping
import os
import sys
from pathlib import Path

from coverage_cutoff import find_coverage_nadir


def plot_distributions(
    groups: Mapping, 
    name: str, 
    metrics: Mapping,
    cutoff: float,
    figsave
):
    from carabiner.mpl import add_legend, grid, figsaver
    import numpy as np

    fig, axes = grid(
        ncol=len(metrics),
        aspect_ratio=1.2,
    )

    for ax, (column, label) in zip(
        axes, metrics.items()
    ):
        for group, data in groups.items():
            values = data[column].dropna()
            if len(values) == 0:
                continue
            ax.hist(
                values,
                histtype="stepfilled",
                edgecolor="black",
                linewidth=.5,
                alpha=.7,
                bins=np.linspace(0., 1., num=81),
                density=True,
                label=f"{group} (n={len(values):,})",
            )

        if column == "target_coverage":
            ax.axvline(
                cutoff,
                color="lightgrey",
            )
        ax.set(
            xlabel=label,
            ylabel="Density",
            xlim=(0., 1.),
        )
    add_legend(ax)

    figsave(fig, name)


def subset(df, column, value=True):
    return df[df[column].eq(value).fillna(False)]


def plot_coverage(df, density, cutoff):

    from carabiner.mpl import add_legend, grid, figsaver
    import numpy as np

    figsave = figsaver(
        output_dir="plots",
        format=("png", "svg", "pdf"),
    )

    populations = {
        "All hits": df,
        "Forward BH": subset(df, "bh"),
        "Restricted RBH": subset(df, "rbh"),
    }

    afdb_populations = {
        "Same cluster": subset(df, "afdb"),
        "Different cluster": subset(df, "afdb", False),
        "Unknown": df[df["afdb"].isna()],
    }

    # Coverage-density fit and selected nadir
    fig, ax = grid(aspect_ratio=1.5)
    values = df["target_coverage"].dropna()
    if len(values) > 0:
        ax.hist(
            values,
            bins=np.linspace(0., 1., num=81),
            histtype="stepfilled",
            edgecolor="dimgray",
            linewidth=.5,
            density=True,
            label="Observed",
        )

    if density is not None:
        ax.plot(
            density["cutoff"],
            np.exp(density["logprob"]),
            label="Gaussian mixture",
            color="dimgrey",
        )

        density.to_csv(
            Path("plots") / "cov-cutoff-loglik.csv",
            index=False,
        )

    ax.axvline(
        cutoff,
        color="lightgrey",
        label=f"Cutoff = {cutoff:.3f}",
    )

    ax.set(
        xlabel="Target coverage",
        ylabel="Density",
        xlim=(0., 1.),
    )

    add_legend(ax)
    figsave(fig, "cov-cutoff")

    # Compare the empirical distributions across populations.
    metrics = {
        "identity": "Sequence identity",
        "target_coverage": "Target coverage",
        "ortholog_coverage": "Ortholog coverage",
    }

    plot_distributions(
        populations,
        "rbh-before-after-hist",
        metrics=metrics,
        cutoff=cutoff,
        figsave=figsave,
    )

    if df["afdb"].notna().any():
        plot_distributions(
            afdb_populations,
            "afdb-cluster-hist",
            metrics=metrics,
            cutoff=cutoff,
            figsave=figsave,
        )

    # Identity versus coverage for each hit population.
    cov_cols = ["target_coverage", "ortholog_coverage"]
    fig, axes = grid(
        len(cov_cols), 
        len(populations),
    )

    for i, (label, data) in enumerate(populations.items()):
        data = data.sample(
            min(100_000, len(data)),
            random_state=42,
        )
        for j, column in enumerate(cov_cols):
            ax = axes[j, i]
            valid = data[["identity", column]].dropna()

            if not valid.empty:
                ax.hexbin(
                    valid["identity"],
                    valid[column],
                    gridsize=60,
                    mincnt=1,
                    bins="log",
                    extent=(0, 1, 0, 1),
                )

            if j == 0:
                ax.axhline(
                    cutoff,
                    linestyle="--",
                    color="grey",
                )
                ax.set_title(label)

            ax.set(
                xlabel="Sequence identity",
                ylabel=metrics[column],
                xlim=(0., 1.),
                ylim=(0, 1),
            )

    figsave(fig, "coverage-identity", df=df)


def main(sample, population, fallback, make_plots):

    import pandas as pd

    if not 0 <= fallback <= 1:
        raise ValueError("Fallback must be in [0, 1]")

    df = pd.read_parquet(sample)
    metadata = pd.read_csv(population)

    density, (cutoff, cutoff_y), method = (
        find_coverage_nadir(
            df["target_coverage"].to_numpy(),
            fallback=fallback,
        )
    )

    print(f"[INFO] Coverage cutoff: {cutoff:.6f} ({method})")

    Path("coverage-cutoff.txt").write_text(
        f"{cutoff:.12g}\n"
    )

    metadata.assign(
        cutoff=cutoff,
        method=method,
        cutoff_log_density=cutoff_y,
        n_fit_pairs=df["target_coverage"].notna().sum(),
        coverage_metric="orthology_target_coverage",
    ).to_csv(
        "coverage-cutoff-method.csv",
        index=False,
    )

    if make_plots:
        os.makedirs("mpl-tmp", exist_ok=True)
        os.environ["MPLCONFIGDIR"] = "mpl-tmp"

        import matplotlib

        matplotlib.use("Agg")

        import matplotlib.pyplot as plt
        import numpy as np
        plot_coverage(df, density, cutoff)


if __name__ == "__main__":

    main(
        sys.argv[1],
        sys.argv[2],
        float(sys.argv[3]),
        sys.argv[4].lower() == "true",
    )
