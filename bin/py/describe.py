    #!/usr/bin/env python

import os
import sys

os.makedirs("mpl-tmp")
os.environ["MPLCONFIGDIR"] = "mpl-tmp"

from carabiner import print_err
from carabiner.mpl import figsaver, scattergrid
import pandas as pd
import numpy as np

from scattergrid.defaults import scattergrid_defaults, subsample


if __name__ == "__main__":

    TABLE = sys.argv[1]

    figsave = figsaver(
        output_dir="plots",
        format=["png", "svg", "pdf"],
        dpi=600,
    )

    df = pd.read_csv(TABLE, sep="\t")
    print_err(f"{df['ortholog_taxon_id'].nunique()=}", file=sys.stderr)
    print_err(f"{df.shape=}", file=sys.stderr)

    df_sampled = subsample(
        df,
        1_000_000,
    )

    fig, axes = scattergrid(
        df_sampled,
        **scattergrid_defaults,
    )
    figsave(fig, "alignment-metrics", df=df_sampled)
