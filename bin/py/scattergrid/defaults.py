HIST_VALUES = (
    "orthology_alignment_length",
    "orthology_mismatches",
    "orthology_gap_openings",
    "orthology_identity",
    "orthology_target_coverage",
    "orthology_e_value",
    "orthology_bit_score",
)
LOG_VALUES = (
    "orthology_e_value",
    "orthology_bit_score",
    "orthology_alignment_length",
    "orthology_mismatches",
    "orthology_gap_openings",
)

scattergrid_defaults = {
    "grid_columns": list(HIST_VALUES),
    "grid_rows": ["orthology_target_coverage", "orthology_identity"],
    "log_cols": list(LOG_VALUES),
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