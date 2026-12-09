#!/usr/bin/env python
"""Plot the taxonomic provenance of orthology hits."""

import os
import sys


POPULATIONS = (
    "All",
    "Coverage",
    "BH",
    "RBH",
)

TARGET_METRICS = {
    "n_target_proteins": "Target proteins",
    "n_ec_numbers": "EC numbers",
}

# Keep only the first row for the scatter plot.
ORTHOLOG_SCATTER_METRICS = {
    "n_ortholog_proteins": "Ortholog proteins",
}

PROPORTION_METRICS = {
    "n_target_proteins": "Target proteins",
    "n_ortholog_taxa": "Ortholog taxa",
    "n_ortholog_proteins": "Ortholog proteins",
}

TAXONOMY_LEVELS = {
    "target_taxon_l1": "ChEMBL taxonomy L1",
    "target_taxon_l2": "ChEMBL taxonomy L2",
    "target_is_human": "Human",
    "target_is_bacteria": "Bacteria",
}


def main(table):

    os.makedirs("mpl-tmp", exist_ok=True)
    os.environ["MPLCONFIGDIR"] = "mpl-tmp"

    import matplotlib
    matplotlib.use("Agg")

    import matplotlib.pyplot as plt
    from matplotlib import rcParams
    from matplotlib.patches import Patch
    import numpy as np
    import pandas as pd

    from carabiner.mpl import (
        grid,
        figsaver,
        add_legend,
    )

    figsave = figsaver(
        output_dir="plots",
        format=["png", "svg", "pdf"],
        dpi=300,
    )

    df = pd.read_csv(
        table,
        sep="\t",
        dtype={
            "target_taxon_id": "string",
            "target_is_human": "boolean",
            "target_is_bacteria": "boolean",
        },
    )

    df["population"] = pd.Categorical(
        df["population"],
        categories=POPULATIONS,
        ordered=True,
    )

    default_cycle = rcParams["axes.prop_cycle"].by_key().get("color", [])

    def normalise_category(x):
        if pd.isna(x):
            return "Unknown"
        return str(x)

    def category_colours(categories):
        """
        Colour rules:
        - Unknown -> dimgrey
        - boolean False -> lightgrey
        - boolean True -> C0
        - otherwise use Carabiner default cycle if enough colours
        - otherwise fall back to matplotlib tab20
        """
        categories = [normalise_category(x) for x in categories]
        mapping = {}

        if "Unknown" in categories:
            mapping["Unknown"] = "dimgrey"

        non_unknown = [c for c in categories if c != "Unknown"]
        bool_like = set(non_unknown).issubset({"True", "False"})

        if bool_like:
            if "False" in categories:
                mapping["False"] = "lightgrey"
            if "True" in categories:
                mapping["True"] = "C0"

        remaining = [c for c in categories if c not in mapping]

        if len(remaining) <= len(default_cycle):
            for i, cat in enumerate(remaining):
                mapping[cat] = default_cycle[i]
        else:
            cmap = plt.get_cmap("tab20", len(remaining))
            for i, cat in enumerate(remaining):
                mapping[cat] = cmap(i)

        return mapping

    #
    # Scatter plot: ortholog taxa vs target-side metrics
    #
    fig, axes = grid(
        nrow=len(ORTHOLOG_SCATTER_METRICS),
        ncol=len(TARGET_METRICS),
        panel_size=3.5,
        aspect_ratio=1.35,
        squeeze=False,
    )

    scatter_colours = {
        "All": "dimgrey",
        "Coverage": "C0",
        "BH": "C1",
        "RBH": "C2",
    }

    for axrow, (y, ylabel) in zip(
        axes, 
        ORTHOLOG_SCATTER_METRICS.items(),
    ):
        for ax, (x, xlabel) in zip(
            axrow, 
            TARGET_METRICS.items(),
        ):
            for population in POPULATIONS:
                group = df.loc[df["population"] == population]
                if group.empty:
                    continue

                ax.scatter(
                    x, y,
                    data=group,
                    s=12,
                    label=population,
                    facecolor="none",
                    edgecolor=scatter_colours.get(population, None),
                    linewidth=.5,
                )

            ax.set(
                xlabel=xlabel,
                ylabel=ylabel,
                xscale="symlog",
                yscale="symlog",
            )

    add_legend(ax)
    figsave(fig, "ortholog-yield-per-target", df=df)

    #
    # Stacked horizontal proportion bars
    #
    def plot_proportions(data, taxonomy_levels, name):

        fig, axes = grid(
            nrow=len(taxonomy_levels),
            ncol=len(POPULATIONS),
            panel_size=3.2,
            aspect_ratio=2.,
            squeeze=False,
        )

        results = []

        metric_keys = list(PROPORTION_METRICS)
        metric_labels = [PROPORTION_METRICS[k] for k in metric_keys]
        y = np.arange(len(metric_keys))

        for axrow, (tax, taxlabel) in zip(
            axes, taxonomy_levels.items()
        ):
            tax_data = data.copy()
            tax_data[tax] = tax_data[tax].map(normalise_category)

            categories = sorted(tax_data[tax].unique())
            colours = category_colours(categories)

            for ax, population in zip(axrow, POPULATIONS):

                group = tax_data.loc[
                    tax_data["population"] == population
                ]

                counts = (
                    group
                    .groupby(tax, observed=True)[metric_keys]
                    .sum()
                    .reindex(categories, fill_value=0)
                    .T
                )

                totals = counts.sum(axis=1)
                proportions = counts.div(
                    totals.where(totals > 0),
                    axis=0,
                )

                for metric in counts.index:
                    for category in counts.columns:
                        results.append({
                            "population": population,
                            "taxonomy_level": tax,
                            "category": category,
                            "metric": metric,
                            "count": counts.loc[metric, category],
                            "proportion": proportions.loc[metric, category],
                        })

                if counts.empty or not totals.gt(0).any():
                    ax.text(
                        0.5,
                        0.5,
                        "No hits",
                        ha="center",
                        va="center",
                        transform=ax.transAxes,
                    )
                    ax.set_yticks(y, metric_labels)
                    ax.set_xlim(0, 1)
                else:
                    left = np.zeros(len(metric_keys), dtype=float)

                    for category in categories:
                        vals = (
                            proportions[category]
                            .reindex(metric_keys)
                            .fillna(0)
                            .to_numpy(dtype=float)
                        )

                        ax.barh(
                            y=y,
                            width=vals,
                            left=left,
                            height=.75,
                            color=colours[category],
                            edgecolor="white",
                            linewidth=.5,
                            label=category,
                        )
                        left += vals

                    ax.set_yticks(y, metric_labels)
                    ax.set_xlim(0, 1)

                ax.set(
                    title=f"{population}: {taxlabel}",
                    xlabel="Proportion",
                    ylabel="",
                )

            legend_handles = [
                Patch(facecolor=colours[c], label=c)
                for c in categories
            ]
            add_legend(
                axrow[-1],
                handles=legend_handles,
                fontsize=8,
            )

        figsave(
            fig,
            name,
            df=pd.DataFrame(
                results,
                columns=[
                    "population",
                    "taxonomy_level",
                    "category",
                    "metric",
                    "count",
                    "proportion",
                ],
            ),
        )

    plot_proportions(
        df,
        TAXONOMY_LEVELS,
        "target-proportions",
    )

    plot_proportions(
        df.loc[
            df["target_is_bacteria"].eq(False).fillna(False)
        ],
        {
            k: v
            for k, v in TAXONOMY_LEVELS.items()
            if k != "target_is_bacteria"
        },
        "target-proportions-no-bacteria",
    )

if __name__ == "__main__":
    main(sys.argv[1])
