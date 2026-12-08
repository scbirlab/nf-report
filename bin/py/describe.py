#!/usr/bin/env python

import os
import sys


def main(orthology: str, orthologs: str):

    # matplotlib reads MPLCONFIGDIR when first imported, so set it up before importing any plotting code
    os.makedirs("mpl-tmp", exist_ok=True)
    os.environ["MPLCONFIGDIR"] = "mpl-tmp"

    from carabiner import print_err
    from carabiner.mpl import figsaver, scattergrid
    import pandas as pd
    import polars as pl

    from scattergrid.defaults import scattergrid_defaults, subsample


    figsave = figsaver(
        output_dir="plots",
        format=["png", "svg", "pdf"],
        dpi=600,
    )

    orthology_df = pl.scan_csv(orthology, separator="\t")
    ortholog_df = pl.scan_csv(orthologs, separator="\t")
    print_err(f"{(
        ortholog_df
        .select(['ortholog_taxon_id'])
        .unique()
        .collect()
        .shape[0]
    )=}")

    df = (
        orthology_df
        .join(
            ortholog_df,
            how="left",
            on="ortholog_uniprot_id",
            validate="m:1",
        )
        .collect()
        .to_pandas()
    )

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

    main(*sys.argv[1:3])
