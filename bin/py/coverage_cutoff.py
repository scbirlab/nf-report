"""Coverage cutoff inference."""

from carabiner import print_err
import numpy as np
import pandas as pd
from sklearn.mixture import GaussianMixture
from scipy.signal import argrelextrema


def find_coverage_nadir(
    coverage_values, 
    fallback: float = 0.5,
    resolution: int = 10_000,
):

    # Returns (density table, (cutoff, log-density at cutoff), method).
    # method is "inferred" only if a real interior minimum of the fitted density exists;
    # otherwise the configured fallback is used and labelled as such.

    coverage_values = np.asarray(coverage_values, dtype=float)
    coverage_values = coverage_values[np.isfinite(coverage_values)]
    if coverage_values.shape[0] < 4 or np.ptp(coverage_values) == 0:
        print_err("Too few or constant coverage values to fit a density; using fallback cutoff")
        return None, (fallback, np.nan), "fallback_insufficient_data"
    
    xs = np.linspace(
        coverage_values.min(), coverage_values.max(), 
        num=resolution,
    )
    gmm = GaussianMixture(
        n_components=4, 
        random_state=42,
    ).fit(coverage_values.reshape(-1, 1))
    logprob = gmm.score_samples(xs.reshape(-1, 1))

    # minima on the log density (monotone in the density, but no underflow)
    minima = argrelextrema(logprob, np.less)[0]
    density = pd.DataFrame({
        "cutoff": xs, 
        "logprob": logprob,
    })

    if len(minima) == 0:
        print_err("No local minimum in coverage density; using fallback cutoff")
        return density, (fallback, np.nan), "fallback_no_minimum"
    
    return density, (xs[minima[-1]], logprob[minima[-1]]), "inferred"
