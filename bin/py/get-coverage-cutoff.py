#!/usr/bin/env python

import os
import sys

from coverage_cutoff import find_coverage_nadir

RBH_KEYS = [
    "target_taxon_id", 
    "target_protein_uniprot_id", 
    "ortholog_taxon_id", 
    "ortholog_uniprot_id",
]


def main(full_table: str, rbh_table: str, fallback: float):

    # matplotlib reads MPLCONFIGDIR when first imported, so set it up before importing any plotting code
    os.makedirs("mpl-tmp", exist_ok=True)
    os.environ["MPLCONFIGDIR"] = "mpl-tmp"

    from carabiner import print_err
    from carabiner.mpl import add_legend, figsaver, grid, scattergrid
    import numpy as np
    import pandas as pd

    from scattergrid.defaults import HIST_VALUES, scattergrid_defaults, subsample

    figsave = figsaver(
        output_dir="plots",
        format=["png", "svg", "pdf"],
        dpi=600,
    )

    df = pd.read_csv(full_table, sep="\t")
    print_err(f"{df['ortholog_taxon_id'].nunique()=}")
    print_err(f"{df.shape=}")

    logprob, (COVERAGE_CUTOFF, cutoff_y), CUTOFF_METHOD = find_coverage_nadir(
        df["orthology_target_coverage"].values, 
        fallback=fallback,
    )
    print_err(f"{COVERAGE_CUTOFF=} ({CUTOFF_METHOD})")
    
    with open("coverage-cutoff.txt", "w") as f:
        print(COVERAGE_CUTOFF, file=f)
    
    os.makedirs("plots", exist_ok=True)
    pd.DataFrame({
        "cutoff": [COVERAGE_CUTOFF], 
        "method": [CUTOFF_METHOD],
    }).to_csv("coverage-cutoff-method.csv", index=False)

    ## Plot profile likelihood
    if logprob is not None:
        fig, axes = grid()
        axes.plot(
            "cutoff",
            "logprob",
            data=logprob,
        )
        if np.isfinite(cutoff_y):
            axes.scatter(
                [COVERAGE_CUTOFF],
                [cutoff_y],
                s=10.,
                c="C1",
            )
        axes.set(
            xlabel="Coverage cutoff",
            ylabel="Log prob. of minimum",
        )
        figsave(fig, "cov-cutoff-loglik", df=logprob)

    ## Plot full grid of interactions
    scattergrid_kwargs = scattergrid_defaults | {
        "grid_rows": ["orthology_target_coverage", "orthology_identity"],
    }
    
    df_sampled = subsample(
        df,
        1_000_000,
    )

    fig, axes = scattergrid(
        df_sampled,
        **scattergrid_kwargs,
    )
    figsave(fig, "cov-cutoff", df=df_sampled)

    ## Plot smaller grid of interactions
    for _x, ax in zip(HIST_VALUES, axes[0]):
        if _x == "orthology_target_coverage":
            plotf = ax.axvline
            if logprob is not None:
                ax.plot(
                    logprob["cutoff"], 
                    np.exp(logprob["logprob"]), 
                    color="dimgrey",
                )
        else:
            plotf = ax.axhline
        plotf(COVERAGE_CUTOFF, color="lightgrey")
    figsave(fig, "cov-cutoff2", df=df_sampled)


    ## Plot smaller grid of interactions after RBH
    df_rbh = pd.read_csv(rbh_table, sep="\t")
    rbh_sampled = subsample(
        df_rbh,
        1_000_000,
    )

    fig, axes = scattergrid(
        rbh_sampled,
        **scattergrid_kwargs,
    )

    for _x, ax in zip(HIST_VALUES, axes[0]):
        plotf = ax.axvline if _x == "orthology_target_coverage" else ax.axhline
        plotf(COVERAGE_CUTOFF, color="lightgrey")
    figsave(fig, "cov-cutoff-rbh", df=rbh_sampled)

    ## Plot historgram of identity and coverage before and after RBH
    fig, axes = grid(ncol=len(HIST_VALUES), aspect_ratio=1.2)

    for ax, col in zip(axes, HIST_VALUES):
        for label, _df in zip(["full", "rbh"], [df, df_rbh]):
            ax.hist(
                col,
                data=_df,
                bins=80,
                density=True,
                label=label,
                histtype="stepfilled",
                edgecolor="dimgrey",
                linewidth=1.,
                alpha=.7,
            )
        ax.set(
            xlabel=col,
            ylabel="Density",
        )
    add_legend(ax)
    figsaver(
        output_dir="plots",
        format="pdf",
        dpi=600,
    )(
        fig, 
        "rbh-before-after-hist", 
        df=df
            .merge(
                df_rbh[RBH_KEYS].drop_duplicates().assign(retained_in_rbh=True),
                on=RBH_KEYS,
                how="left",
            )
            .assign(retained_in_rbh=lambda x: x["retained_in_rbh"].fillna(False).astype(bool))
        ,
    )


if __name__ == "__main__":

    main(sys.argv[1], sys.argv[2], float(sys.argv[3]))
