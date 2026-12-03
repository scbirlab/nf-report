#!/usr/bin/env python

import os
import sys


def main(table: str):

    # matplotlib reads MPLCONFIGDIR when first imported, so set it up before importing any plotting code
    os.makedirs("mpl-tmp", exist_ok=True)
    os.environ["MPLCONFIGDIR"] = "mpl-tmp"

    from carabiner import print_err
    from carabiner.mpl import figsaver, scattergrid
    import pandas as pd

    from scattergrid.defaults import scattergrid_defaults, subsample


    figsave = figsaver(
        output_dir="plots",
        format=["png", "svg", "pdf"],
        dpi=600,
    )

    df = pd.read_csv(table, sep="\t")
    print_err(f"{df['ortholog_taxon_id'].nunique()=}")
    print_err(f"{df.shape=}")

    df_sampled = subsample(
        df,
        1_000_000,
    )

    fig, axes = scattergrid(
        df_sampled,
        **scattergrid_defaults,
    )
    figsave(fig, "alignment-metrics", df=df_sampled)


if __name__ == "__main__":

    main(sys.argv[1])
