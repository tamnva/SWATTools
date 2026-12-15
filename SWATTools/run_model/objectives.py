"""Calibration objective functions for observed and simulated series. """

from __future__ import annotations

from typing import Sequence

import numpy as np
import pandas as pd


def _paired_values(
    observed: Sequence[float] | pd.Series,
    simulated: Sequence[float] | pd.Series,
) -> tuple[np.ndarray, np.ndarray]:
    obs = pd.to_numeric(pd.Series(observed), errors="coerce")
    sim = pd.to_numeric(pd.Series(simulated), errors="coerce")
    if len(obs) != len(sim):
        raise ValueError("observed and simulated series must have the same length")
    valid = obs.notna() & sim.notna()
    if not valid.any():
        raise ValueError("observed and simulated series have no paired values")
    return obs[valid].to_numpy(dtype=float), sim[valid].to_numpy(dtype=float)


def nse(observed: Sequence[float] | pd.Series, simulated: Sequence[float] | pd.Series) -> float:
    """Return Nash-Sutcliffe efficiency; higher values are better."""
    obs, sim = _paired_values(observed, simulated)
    denominator = np.sum((obs - np.mean(obs)) ** 2)
    return float(1 - np.sum((sim - obs) ** 2) / denominator) if denominator else float("nan")


def kge(observed: Sequence[float] | pd.Series, simulated: Sequence[float] | pd.Series) -> float:
    """Return Kling-Gupta efficiency; higher values are better."""
    obs, sim = _paired_values(observed, simulated)
    if len(obs) < 2 or np.std(obs, ddof=1) == 0 or np.mean(obs) == 0:
        return float("nan")
    correlation = float(np.corrcoef(obs, sim)[0, 1])
    variability = np.std(sim, ddof=1) / np.std(obs, ddof=1)
    bias = np.mean(sim) / np.mean(obs)
    return float(1 - np.sqrt((correlation - 1) ** 2 + (variability - 1) ** 2 + (bias - 1) ** 2))


def r_squared(observed: Sequence[float] | pd.Series, simulated: Sequence[float] | pd.Series) -> float:
    """Return squared Pearson correlation; higher values are better."""
    obs, sim = _paired_values(observed, simulated)
    if len(obs) < 2 or np.std(obs) == 0 or np.std(sim) == 0:
        return float("nan")
    return float(np.corrcoef(obs, sim)[0, 1] ** 2)


def rmse(observed: Sequence[float] | pd.Series, simulated: Sequence[float] | pd.Series) -> float:
    """Return root mean square error; lower values are better."""
    obs, sim = _paired_values(observed, simulated)
    return float(np.sqrt(np.mean((sim - obs) ** 2)))


def mae(observed: Sequence[float] | pd.Series, simulated: Sequence[float] | pd.Series) -> float:
    """Return mean absolute error; lower values are better."""
    obs, sim = _paired_values(observed, simulated)
    return float(np.mean(np.abs(sim - obs)))


def pbias(observed: Sequence[float] | pd.Series, simulated: Sequence[float] | pd.Series) -> float:
    """Return percent bias; values closer to zero are better."""
    obs, sim = _paired_values(observed, simulated)
    total_observed = np.sum(obs)
    return float(100 * np.sum(sim - obs) / total_observed) if total_observed else float("nan")


OBJECTIVE_FUNCTIONS = {
    "nse": nse,
    "kge": kge,
    "r2": r_squared,
    "rmse": rmse,
    "mae": mae,
    "pbias": pbias,
}
_MINIMIZE_OBJECTIVES = {"rmse", "mae"}


def calculate_objective(
    observed: Sequence[float] | pd.Series,
    simulated: Sequence[float] | pd.Series,
    objective: str = "nse",
) -> float:
    """Calculate one supported calibration objective."""
    try:
        function = OBJECTIVE_FUNCTIONS[objective.lower()]
    except KeyError as error:
        supported = ", ".join(sorted(OBJECTIVE_FUNCTIONS))
        raise ValueError(f"unknown objective {objective!r}; choose from {supported}") from error
    return function(observed, simulated)


__all__ = ["OBJECTIVE_FUNCTIONS", "calculate_objective", "kge", "mae", "nse",
           "pbias", "r_squared", "rmse"]
