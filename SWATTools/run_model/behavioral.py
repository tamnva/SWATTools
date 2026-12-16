"""Threshold selection and empirical uncertainty plots for SWAT ensembles."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Sequence

import numpy as np
import pandas as pd

from .objectives import OBJECTIVE_FUNCTIONS


def select_behavioral_simulations(
    performance: pd.DataFrame,
    *,
    metric: str,
    threshold: float,
    variables: Sequence[int],
    period: str = "calibration",
) -> pd.DataFrame:
    """Return all simulation scores, selection flags, and best-first ranks.

    Average equally over the requested variables for one period. All requested
    variable scores must be finite. NSE/KGE/r2 use >= threshold; RMSE/MAE
    and absolute PBIAS use <= threshold. Missing pairs already excluded by
    calculate_performance_table remain excluded; valid scores with warnings
    are retained. The original table is never modified.
    """
    metric = metric.lower()
    if metric not in OBJECTIVE_FUNCTIONS:
        raise ValueError(f"Unknown metric: {metric}")
    requested = list(variables)
    if not requested or len(set(requested)) != len(requested):
        raise ValueError("Select one or more distinct variable numbers")
    if not np.isfinite(threshold):
        raise ValueError("threshold must be finite")
    required = {"simulation", "variable_number", "period", metric}
    if not required.issubset(performance):
        raise ValueError(f"Performance table requires {sorted(required)}")
    selected = performance.loc[
        performance.variable_number.isin(requested) & performance.period.eq(period)
    ].copy()
    if selected.duplicated(["simulation", "variable_number"]).any():
        raise ValueError("Duplicate variable/simulation scores in selected period")
    lower_is_better = metric in {"rmse", "mae", "pbias"}
    rows = []
    for simulation in performance.simulation.drop_duplicates():
        group = selected.loc[selected.simulation.eq(simulation)].set_index("variable_number")
        values = pd.to_numeric(group[metric].reindex(requested), errors="coerce")
        valid = bool(np.isfinite(values).all())
        # Absolute bias prevents opposite-signed biases from cancelling across variables.
        score = float((values.abs() if metric == "pbias" else values).mean()) if valid else np.nan
        accepted = valid and (score <= threshold if lower_is_better else score >= threshold)
        rows.append({"simulation": simulation, "metric": metric, "average_performance": score,
                     "threshold": threshold, "behavioral": accepted, "period": period,
                     "variables": ",".join(map(str, requested)),
                     "error": "" if valid else "Missing or undefined score for a selected variable"})
    result = pd.DataFrame(rows)
    if result.empty:
        raise ValueError("Performance table contains no simulations")
    result = result.sort_values(
        ["average_performance", "simulation"], ascending=[lower_is_better, True],
        na_position="last", kind="stable",
    ).reset_index(drop=True)
    result["rank"] = result.average_performance.rank(method="min", ascending=lower_is_better)
    return result


def add_observed_data(
    ax, observed_files: Sequence[str | Path], variable: int,
) -> pd.DataFrame | None:
    """Add the matching observed series as a distinct line on a plot axis."""
    matches = [Path(p) for p in observed_files if Path(p).stem.lower() == f"obs_var_{variable}"]
    if not matches:
        return None
    if len(matches) != 1:
        raise ValueError(f"Multiple observed files for variable {variable}")
    frame = pd.read_csv(matches[0], sep=None, engine="python")
    frame.columns = frame.columns.str.strip().str.lower()
    frame["date"] = pd.to_datetime(frame["date"], errors="raise")
    if frame.date.isna().any() or frame.date.duplicated().any():
        raise ValueError("Observed dates must be valid and unique")
    frame["value"] = pd.to_numeric(frame["value"], errors="coerce")
    # NaN gaps remain gaps in the observed line rather than becoming interpolated values.
    frame.loc[~np.isfinite(frame.value), "value"] = np.nan
    frame = frame.sort_values("date")
    ax.plot(frame.date, frame.value, color="#d56a28", linewidth=1.1,
            alpha=0.85, label="Observed", zorder=4)
    return frame


def plot_behavioral_simulations(
    selection: pd.DataFrame,
    manifest_file: str | Path | dict,
    *,
    variables: Sequence[int],
    observed_files: Sequence[str | Path] = (),
    performance: pd.DataFrame | None = None,
    variable_labels: dict[int, str] | None = None,
):
    """Return (matplotlib Figure, uncertainty DataFrame) without writing files.

    selection is returned by select_behavioral_simulations. Percentiles are
    unweighted across selected simulations with identical dates and finite values.
    With performance supplied, each panel's best run uses that variable's score
    among behavioral runs, in the selection period; otherwise use the aggregate
    best run. The band is empirical ensemble spread, not coverage certification.
    """
    import matplotlib.dates as mdates
    import matplotlib.pyplot as plt

    manifest = (json.loads(Path(manifest_file).read_text(encoding="utf-8"))
                if isinstance(manifest_file, (str, Path)) else manifest_file)
    if not manifest.get("completed"):
        raise ValueError("Cannot plot an incomplete run")
    accepted = selection.loc[selection.behavioral].sort_values("rank")
    if accepted.empty:
        raise ValueError("No simulations meet the behavioral threshold")
    if selection.metric.nunique() != 1 or selection.period.nunique() != 1:
        raise ValueError("Selection must use one metric and one period")
    requested = list(variables)
    if not requested or len(set(requested)) != len(requested):
        raise ValueError("Select distinct plotting variables")
    metric, period = selection.iloc[0][["metric", "period"]]
    lower_is_better = metric in {"rmse", "mae", "pbias"}
    bands = []
    with plt.rc_context({"font.family": "DejaVu Sans", "font.size": 10,
                         "axes.spines.top": False, "axes.spines.right": False}):
        fig, axes = plt.subplots(len(requested), 1, figsize=(14, 4 * len(requested)),
                                 squeeze=False, constrained_layout=True)
        for ax, variable in zip(axes[:, 0], requested, strict=True):
            files = [p for p in manifest["output_files"]
                     if Path(p).name.endswith(f"_variable_{variable}.csv")]
            if not files:
                raise ValueError(f"No simulation output for variable {variable}")
            frame = pd.concat([pd.read_csv(p) for p in files], ignore_index=True)
            frame = frame.loc[frame.parameterset.isin(accepted.simulation)].copy()
            frame["date"] = pd.to_datetime(frame.date, errors="raise")
            matrix = frame.pivot(index="date", columns="parameterset", values="value").sort_index()
            matrix = matrix.reindex(columns=accepted.simulation)
            if matrix.empty or matrix.index.isna().any() or not np.isfinite(matrix.to_numpy()).all():
                raise ValueError("Behavioral outputs require common dates and finite values for every run")
            best = accepted.iloc[0].simulation
            if performance is not None:
                scores = performance.loc[
                    performance.variable_number.eq(variable) & performance.period.eq(period)
                    & performance.simulation.isin(accepted.simulation), ["simulation", metric]
                ].copy()
                scores["score"] = pd.to_numeric(scores[metric], errors="coerce")
                if metric == "pbias":
                    scores["score"] = scores.score.abs()
                scores = scores.loc[np.isfinite(scores.score)]
                if scores.empty or scores.simulation.duplicated().any():
                    raise ValueError(f"Cannot identify best simulation for variable {variable}")
                best = scores.sort_values(["score", "simulation"], ascending=[lower_is_better, True]).iloc[0].simulation
            quantiles = matrix.quantile([0.025, 0.5, 0.975], axis=1).T
            ax.set_facecolor("#f5f8fc")
            ax.fill_between(matrix.index, quantiles[0.025], quantiles[0.975],
                            color="#54b8bf", alpha=0.35, label="95% ensemble interval (2.5–97.5%)")
            ax.plot(matrix.index, quantiles[0.5], color="#269a9b", linewidth=0.9,
                    linestyle="--", label="Behavioral median")
            ax.plot(matrix.index, matrix[best], color="#244f83", linewidth=1.2,
                    label=f"Best behavioral simulation · {best:g}")
            add_observed_data(ax, observed_files, variable)
            ax.set_title(f"Variable {variable}  |  {len(accepted)} behavioral simulations", loc="left", weight="bold")
            ax.set_ylabel((variable_labels or {}).get(variable, "Model output (native units)"))
            ax.grid(axis="y", alpha=0.2)
            ax.xaxis.set_major_locator(mdates.AutoDateLocator())
            ax.xaxis.set_major_formatter(mdates.ConciseDateFormatter(ax.xaxis.get_major_locator()))
            ax.legend(loc="upper right", frameon=False, fontsize=8)
            bands.append(pd.DataFrame({"date": matrix.index, "variable_number": variable,
                                      "lower_2_5": quantiles[0.025].values,
                                      "median": quantiles[0.5].values,
                                      "upper_97_5": quantiles[0.975].values,
                                      "best_simulation": best, "best_value": matrix[best].values}))
        comparison = "≤" if lower_is_better else "≥"
        fig.suptitle(f"Behavioral SWAT ensemble · average {metric.upper()} {comparison} "
                     f"{selection.iloc[0].threshold:g} · {period}", fontsize=15, weight="bold")
    return fig, pd.concat(bands, ignore_index=True)
