HIST_VALUES = (
    "alignment_length",
    "mismatches",
    "gap_openings",
    "target_ortholog_identity",
    "target_ortholog_coverage",
    "e_value",
    "bit_score",
)
LOG_VALUES = (
    "e_value",
    "bit_score",
    "alignment_length",
    "mismatches",
    "gap_openings",
)

scattergrid_defaults = {
    "grid_columns": list(HIST_VALUES),
    "grid_rows": ["target_ortholog_coverage", "target_ortholog_identity"],
    "log": list(LOG_VALUES),
    "n_bins": 80,
    "scatter_opts": {
        "s": 5., 
        "facecolor": "none", 
        "edgecolor": "C0",
        "linewidth": .5,
    },
    "hist_opts": {"density": True},
}

def subsample(
    df,
    n: int = 100,
    seed: int = 42,
    log_cols=None
):
    if log_cols is None:
        log_cols = LOG_VALUES
    return df.sample(
        min(n, df.shape[0]), 
        random_state=seed,
    ).assign(**{
        col: lambda x, c=col: x[c].astype(float) 
        for col in log_cols
        if col in df
    })