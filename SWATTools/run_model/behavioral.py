"""Threshold selection and empirical uncertainty plots for SWAT ensembles."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Sequence

import numpy as np
import pandas as pd

from ..config import DEFAULT_CONFIG, read_config_section
from .objectives import OBJECTIVE_FUNCTIONS, calculate_performance_table, worker_variable


_UNCERTAINTY_COLUMNS = ("date", "variable_number", "lower_2_5", "median",
                        "upper_97_5", "best_simulation", "best_value")


def find_behavioral_simulations_from_config(
    config_file: str | Path = DEFAULT_CONFIG,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Return flagged performance rows and daily behavioral series from an existing run.

    Only the find_behavioral_simulation section is read for settings. Paths are
    relative to the config. The boolean flag applies to the whole simulation,
    including its validation rows. Best runs are ranked separately per output
    variable in the chosen period. If none qualify, the series table is empty.
    """
    path = Path(config_file).expanduser().resolve()
    settings = read_config_section(path, "find_behavioral_simulation")
    required = {"manifest_file", "observed_files", "variables", "metric", "threshold", "period"}
    missing = required - settings.keys()
    unknown = settings.keys() - required - {"output_variables"}
    if missing or unknown:
        raise ValueError(f"Behavioral config: missing fields {sorted(missing)}, unknown fields {sorted(unknown)}")
    metric, period, threshold = settings["metric"], settings["period"], settings["threshold"]
    if not isinstance(metric, str) or metric.lower() not in OBJECTIVE_FUNCTIONS:
        raise ValueError(f"metric must be one of {', '.join(OBJECTIVE_FUNCTIONS)}")
    if period not in ("calibration", "validation", "all"):
        raise ValueError("period must be calibration, validation, or all")
    if type(threshold) not in (int, float) or not np.isfinite(threshold):
        raise ValueError("threshold must be a finite number")
    for key in ("variables", "output_variables"):
        if key in settings:
            numbers = settings[key]
            if (not isinstance(numbers, list) or not numbers
                    or any(type(n) is not int or n < 1 for n in numbers)
                    or len(set(numbers)) != len(numbers)):
                raise ValueError(f"{key} must list distinct positive variable numbers")
    manifest_name, observations = settings["manifest_file"], settings["observed_files"]
    if not isinstance(manifest_name, str) or not manifest_name.strip():
        raise ValueError("manifest_file must be a path to a completed run manifest")
    if (not isinstance(observations, list) or not observations
            or any(not isinstance(p, str) or not p.strip() for p in observations)):
        raise ValueError("observed_files must be a nonempty list of observed CSV paths")

    manifest_file = path.parent / manifest_name
    manifest = json.loads(manifest_file.read_text(encoding="utf-8-sig"))
    if not isinstance(manifest, dict) or not manifest.get("completed"):
        raise ValueError(f"Expected a completed run manifest: {manifest_file}")
    files = manifest.get("output_files")
    if not isinstance(files, list) or not files or any(not isinstance(p, str) for p in files):
        raise ValueError(f"Manifest does not list extracted output files: {manifest_file}")
    # Resolve relative output entries against the manifest, not the caller's working directory.
    manifest["output_files"] = [manifest_file.parent / p for p in files]
    observed_paths = [path.parent / p for p in observations]
    for observed in observed_paths:
        if not observed.is_file():
            raise FileNotFoundError(f"Observed data file not found: {observed}")
    performance = calculate_performance_table(observed_paths, manifest)
    if performance is None:
        raise ValueError("Could not calculate performance from the manifest and observed files")
    known_variables = set(performance.variable_number)
    output_variables = settings.get("output_variables", sorted(known_variables))
    unavailable = (set(settings["variables"]) | set(output_variables)) - known_variables
    if unavailable:
        raise ValueError(f"No paired observed files and outputs for variables {sorted(unavailable)}")
    selection = select_behavioral_simulations(
        performance, metric=metric, threshold=threshold, variables=settings["variables"], period=period,
    )
    accepted = selection.loc[selection.behavioral, "simulation"]
    performance["behavioral"] = performance["simulation"].isin(accepted)
    series = (
        behavioral_uncertainty_table(selection, manifest, variables=output_variables,
                                     performance=performance)
        if not accepted.empty else pd.DataFrame(columns=_UNCERTAINTY_COLUMNS)
    )
    return performance, series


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


def read_behavioral_observations(
    observed_files: Sequence[str | Path], variable: int, manifest: dict | None = None,
) -> pd.DataFrame | None:
    """Read the matching observed series, keeping gaps for plotting."""
    names = (manifest or {}).get("observed_filenames", [])
    accepted = {f"obs_var_{variable}.csv"}
    if 1 <= variable <= len(names) and names.count(names[variable - 1]) == 1:
        accepted.add(names[variable - 1])
    matches = [Path(p) for p in observed_files if Path(p).name.lower() in accepted]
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
    return frame


def add_observed_data(
    ax, observed_files: Sequence[str | Path], variable: int, manifest: dict | None = None,
) -> pd.DataFrame | None:
    """Add the matching observed series as a distinct line on a plot axis."""
    frame = read_behavioral_observations(observed_files, variable, manifest)
    if frame is not None:
        ax.plot(frame.date, frame.value, color="#d56a28", linewidth=1.1,
                alpha=0.85, label="Observed", zorder=4)
    return frame


def behavioral_uncertainty_table(
    selection: pd.DataFrame,
    manifest_file: str | Path | dict,
    *,
    variables: Sequence[int],
    performance: pd.DataFrame | None = None,
) -> pd.DataFrame:
    """Calculate unweighted percentile bounds and best runs for both plotting backends.

    Every accepted simulation must have finite values on the same dates.
    With performance supplied, rank the best run separately for each variable.
    """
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
    for variable in requested:
        files = [p for p in manifest["output_files"]
                 if worker_variable(p, manifest.get("observed_filenames", [])) == variable]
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
        bands.append(pd.DataFrame({"date": matrix.index, "variable_number": variable,
                                  "lower_2_5": quantiles[0.025].values,
                                  "median": quantiles[0.5].values,
                                  "upper_97_5": quantiles[0.975].values,
                                  "best_simulation": best, "best_value": matrix[best].values}))
    return pd.concat(bands, ignore_index=True)


def plot_behavioral_simulations(
    selection: pd.DataFrame,
    manifest_file: str | Path | dict,
    *,
    variables: Sequence[int],
    observed_files: Sequence[str | Path] = (),
    performance: pd.DataFrame | None = None,
    variable_labels: dict[int, str] | None = None,
):
    """Return a static Matplotlib figure and the shared uncertainty table."""
    import matplotlib.dates as mdates
    import matplotlib.pyplot as plt

    manifest = (json.loads(Path(manifest_file).read_text(encoding="utf-8"))
                if isinstance(manifest_file, (str, Path)) else manifest_file)
    band = behavioral_uncertainty_table(
        selection, manifest, variables=variables, performance=performance,
    )
    metric, period = selection.iloc[0][["metric", "period"]]
    lower_is_better = metric in {"rmse", "mae", "pbias"}
    count = int(selection.behavioral.sum())
    with plt.rc_context({"font.family": "DejaVu Sans", "font.size": 10,
                         "axes.spines.top": False, "axes.spines.right": False}):
        fig, axes = plt.subplots(len(variables), 1, figsize=(14, 4 * len(variables)),
                                 squeeze=False, constrained_layout=True)
        for ax, variable in zip(axes[:, 0], variables, strict=True):
            values = band.loc[band.variable_number.eq(variable)]
            best = values.best_simulation.iloc[0]
            ax.set_facecolor("#f5f8fc")
            ax.fill_between(values.date, values.lower_2_5, values.upper_97_5,
                            color="#54b8bf", alpha=0.35, label="95% ensemble interval (2.5–97.5%)")
            ax.plot(values.date, values['median'], color="#269a9b", linewidth=0.9,
                    linestyle="--", label="Behavioral median")
            ax.plot(values.date, values.best_value, color="#244f83", linewidth=1.2,
                    label=f"Best behavioral simulation · {best}")
            add_observed_data(ax, observed_files, variable, manifest)
            ax.set_title(f"Variable {variable}  |  {count} behavioral simulations", loc="left", weight="bold")
            ax.set_ylabel((variable_labels or {}).get(variable, "Model output (native units)"))
            ax.grid(axis="y", alpha=0.2)
            ax.xaxis.set_major_locator(mdates.AutoDateLocator())
            ax.xaxis.set_major_formatter(mdates.ConciseDateFormatter(ax.xaxis.get_major_locator()))
            ax.legend(loc="upper right", frameon=False, fontsize=8)
        comparison = "≤" if lower_is_better else "≥"
        fig.suptitle(f"Behavioral SWAT ensemble · average {metric.upper()} {comparison} "
                     f"{selection.iloc[0].threshold:g} · {period}", fontsize=15, weight="bold")
    return fig, band
