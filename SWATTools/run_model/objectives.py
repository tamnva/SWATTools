"""Calibration objective functions for observed and simulated series. """

from __future__ import annotations

import json
from pathlib import Path
import re
from typing import Sequence
import warnings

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


def _performance_series(frame: pd.DataFrame) -> pd.DataFrame:
    """Validate dates before a merge can accidentally multiply or shift pairs."""
    frame = frame.copy()
    frame["date"] = pd.to_datetime(frame["date"], format="%Y-%m-%d", errors="raise")
    if frame.empty or frame.date.isna().any() or frame.date.duplicated().any():
        raise ValueError("Series must contain nonempty, unique, valid dates")
    frame["value"] = pd.to_numeric(frame["value"], errors="coerce")
    return frame


def worker_observation_name(path: str | Path) -> str | None:
    """Strip only the final worker suffix, retaining underscores in variable names."""
    match = re.fullmatch(r"(.+)_worker_[1-9]\d*\.csv", Path(path).name.lower())
    return f"{match[1]}.csv" if match else None


def worker_variable(path: str | Path, names: Sequence[str]) -> int | None:
    """Resolve named outputs using manifest order, retaining legacy run support."""
    legacy = re.fullmatch(r"output_worker_\d+_variable_(\d+)\.csv", Path(path).name)
    if legacy:
        return int(legacy[1])
    name = worker_observation_name(path)
    return names.index(name) + 1 if name and names.count(name) == 1 else None


def calculate_performance_table(
    observed_files: Sequence[str | Path],
    manifest_file: str | Path | Sequence[str | Path] | dict,
) -> pd.DataFrame | None:
    """Score extracted SWAT ensembles using every registered objective.

    Pass observed ``column_name_location.csv`` paths and the ``run_manifest.json`` path
    returned by ``run_swat_from_config``. The manifest's output files are
    loaded internally; a manifest dictionary or explicit output-file sequence
    is also accepted for compatibility. Extracted files must use
    ``column_name_location_worker_W.csv`` with date/value/parameterset columns.
    Only simulation variables named by the observed files are loaded.
    Observations use date/value and optionally calibration_or_validation.
    Dates must be YYYY-MM-DD. Variable N must represent the same unit, quantity
    and timestep, with the same units, in both files; no conversion is applied.

    Each observed date must exist in the simulation (extra simulation dates are
    allowed). Nonfinite pairs are excluded with a warning and paired_dates
    records the usable count. No interpolation or positional pairing is used.
    Period labels split calibration and validation; blank labels are excluded.
    Without a period column, all observations are scored as period 'all'.

    Return a flat DataFrame with variable_number, simulation (the parameter-set
    ID), period, lowercase metric names, paired_dates and error. Each combination
    has its own row; no simulations or variables are averaged together.
    Unscorable rows/metrics contain NaN and emit
    UserWarning; unreadable simulation inputs with no recoverable IDs return None.
    This function never reruns SWAT or modifies inputs.
    """
    def warn(message: str) -> None:
        warnings.warn(message, UserWarning, stacklevel=3)

    manifest_input = isinstance(manifest_file, (str, Path, dict))
    if isinstance(manifest_file, (str, Path)):
        try:
            manifest_file = json.loads(Path(manifest_file).read_text(encoding="utf-8"))
        except (OSError, UnicodeError, json.JSONDecodeError) as error:
            warn(f"Cannot load run manifest: {error}")
            return None

    if isinstance(manifest_file, dict):
        if not manifest_file.get("completed"):
            warn("Cannot score an incomplete SWAT run")
            return None
        simulated_files = manifest_file.get("output_files", [])
    else:
        simulated_files = manifest_file

    expected = manifest_file.get("observed_filenames", []) if isinstance(manifest_file, dict) else []
    if not expected:
        expected = list(dict.fromkeys(name for path in simulated_files
                                      if (name := worker_observation_name(path))))
    observations: dict[int, Path] = {}
    try:
        for filename in observed_files:
            path = Path(filename)
            match = re.fullmatch(r"obs_var_(\d+)\.csv", path.name, re.IGNORECASE)
            if match:
                number = int(match[1])
            elif expected.count(path.name.lower()) == 1:
                number = expected.index(path.name.lower()) + 1
            else:
                raise ValueError(f"Unknown or ambiguous observed filename: {path.name}")
            if number in observations:
                raise ValueError(f"Duplicate observations for variable {number}: {path.name}")
            observations[number] = path
        if not observations:
            raise ValueError("No observed files supplied")
    except (ValueError, TypeError) as error:
        warn(str(error))
        return None

    if manifest_input:
        requested_variables = set(observations)
        # A manifest can contain many variables; score only variables requested by observations.
        simulated_files = [
            filename
            for filename in simulated_files
            if worker_variable(filename, expected) in requested_variables
        ]
    simulations: dict[int, list[pd.DataFrame]] = {}
    try:
        for filename in simulated_files:
            path = Path(filename)
            number = worker_variable(path, expected)
            if number is None:
                raise ValueError(f"Unrecognized extracted output filename: {path.name}")
            frame = pd.read_csv(path)
            if not {"date", "value", "parameterset"}.issubset(frame):
                raise ValueError(f"{path.name} requires date, value and parameterset columns")
            if frame.empty or frame.parameterset.isna().any():
                raise ValueError(f"{path.name} has no rows or has missing parameter-set IDs")
            simulations.setdefault(number, []).append(frame)
        if not simulations:
            raise ValueError("No extracted simulation files supplied")
    except (OSError, ValueError, TypeError, UnicodeError) as error:
        # A partial ensemble must not look like a complete performance table.
        warn(f"Cannot load simulation outputs: {error}")
        return None

    for variable in observations.keys() - simulations.keys():
        warn(f"Observed variable {variable} has no extracted simulation output")

    rows = []
    for variable, frames in sorted(simulations.items()):
        measured = None
        observed_error = ""
        periods = ["all"]
        try:
            if variable not in observations:
                raise ValueError(f"Missing obs_var_{variable}.csv")
            # Match the GUI's comma/semicolon-separated observed CSV convention.
            measured = pd.read_csv(observations[variable], sep=None, engine="python")
            measured.columns = measured.columns.str.strip().str.lower()
            measured = _performance_series(measured)
            if "calibration_or_validation" in measured:
                labels = measured.calibration_or_validation.fillna("").astype(str).str.strip().str.lower()
                if not labels.isin(["", "calibration", "validation"]).all():
                    raise ValueError("Invalid calibration_or_validation labels")
                measured["calibration_or_validation"] = labels
                periods = ["calibration", "validation"]
        except (OSError, ValueError, KeyError, TypeError, UnicodeError) as error:
            observed_error = str(error)

        # Combine workers before grouping: duplicate dates across workers are invalid too.
        combined = pd.concat(frames, ignore_index=True)
        for parameter_id, simulation in combined.groupby("parameterset", sort=False):
            for period in periods:
                # Expose IDs as normal columns so users can filter without unpacking groups.
                row = {"variable_number": variable, "simulation": parameter_id, "period": period,
                       "paired_dates": 0, **dict.fromkeys(OBJECTIVE_FUNCTIONS, float("nan")),
                       "error": ""}
                issues = []
                try:
                    if observed_error:
                        raise ValueError(observed_error)
                    selected = measured if period == "all" else measured.loc[
                        measured.calibration_or_validation.eq(period)]
                    simulated = _performance_series(simulation)
                    if selected.empty:
                        raise ValueError(f"No observations for period {period}")
                    # A left merge detects missing dates instead of silently scoring a shorter period.
                    paired = selected[["date", "value"]].merge(
                        simulated[["date", "value"]], on="date", how="left",
                        suffixes=("_obs", "_sim"), indicator=True, validate="one_to_one")
                    if paired["_merge"].ne("both").any():
                        raise ValueError("Observed dates do not all match simulated dates")
                    valid = np.isfinite(paired.value_obs) & np.isfinite(paired.value_sim)
                    if not valid.all():
                        invalid = paired.loc[~valid]
                        missing_observed = int((~np.isfinite(invalid.value_obs)).sum())
                        missing_simulated = int((~np.isfinite(invalid.value_sim)).sum())
                        invalid_dates = ", ".join(
                            invalid.date.dt.strftime("%Y-%m-%d").tolist()
                        )
                        issues.append(
                            f"Excluded {len(invalid)} pairs with missing/non-finite values "
                            f"(observed: {missing_observed}, simulated: {missing_simulated}; "
                            f"dates: {invalid_dates})"
                        )
                    paired = paired.loc[valid]
                    row["paired_dates"] = len(paired)
                    if paired.empty:
                        raise ValueError("No finite paired values")
                    obs = paired.value_obs.to_numpy(dtype=float)
                    sim = paired.value_sim.to_numpy(dtype=float)
                    for name, function in OBJECTIVE_FUNCTIONS.items():
                        try:
                            # Undefined correlations/divisions are reported consistently below.
                            with np.errstate(all="ignore"):
                                score = float(function(obs, sim))
                            if not np.isfinite(score):
                                raise ValueError("undefined for these paired values")
                            row[name] = score
                        except (ArithmeticError, ValueError, TypeError) as error:
                            issues.append(f"{name}: {error}")
                except (ValueError, KeyError, TypeError) as error:
                    issues.append(str(error))
                row["error"] = "; ".join(issues)
                if issues:
                    warn(f"Variable {variable}, parameter set {parameter_id}, {period}: {row['error']}")
                rows.append(row)
    return pd.DataFrame(rows)


__all__ = ["OBJECTIVE_FUNCTIONS", "calculate_objective", "calculate_performance_table", "kge", "mae", "nse",
           "pbias", "r_squared", "rmse"]
