"""GUI-driven SWAT runs and date-aligned plotting data."""

from __future__ import annotations

import json
import math
import shutil
from contextlib import contextmanager
from collections.abc import Iterator
from pathlib import Path
from uuid import uuid4

import pandas as pd
import numpy as np

from .selection_json import selection_json
from .observed_file_names import observed_file_names
from .output_catalogue import LOCATIONS, normalize_outputs, variable_name
from .objectives import OBJECTIVE_FUNCTIONS, calculate_performance_table
from SWATTools.config import read_config, rebase_setup_paths


@contextmanager
def _calibration_workspace(work: Path, model_dir: str | Path, *, overwrite: bool) -> Iterator[None]:
    source = Path(model_dir).expanduser().resolve()
    if work == source or work.is_relative_to(source) or source.is_relative_to(work):
        raise ValueError("Calibration run folder must not overlap the source TxtInOut model")
    if not (source / "file.cio").is_file():
        raise FileNotFoundError(f"Source TxtInOut has no file.cio: {source}")
    work.mkdir(parents=True, exist_ok=overwrite)
    lock = work / ".running"
    try:
        lock.touch(exist_ok=False)
    except FileExistsError as error:
        raise FileExistsError(f"A calibration run is already using {work}") from error
    try:
        if overwrite:
            # Start workers from fresh model copies rather than mixing two runs.
            folders = [work / name for name in ("results", "observed")]
            for folder in folders:
                if folder.resolve() != folder:
                    raise ValueError(f"Cannot replace a linked run folder: {folder}")
            for folder in folders:
                if folder.exists():
                    shutil.rmtree(folder)
            for name in ("performance.csv", "parameter_sets.csv"):
                (work / name).unlink(missing_ok=True)
        yield
    finally:
        lock.unlink()


def run_manual_swat(
    model_dir: str | Path,
    executable: str | Path,
    metadata: str | Path,
    working_folder: str | Path,
    selection: pd.DataFrame,
    values: dict[str, float],
    outputs: pd.DataFrame,
    *,
    run_directory: str | Path | None = None,
    constituent_processes: bool | None = None,
    overwrite: bool = False,
) -> dict:
    """Run exactly the supplied slider values, without sampling or source edits."""
    names = selection["Parameter"].astype(str).str.strip().tolist()
    sampled = []
    for row, name in zip(selection.itertuples(index=False), names, strict=True):
        value = float(values[name])
        lower, upper = float(str(row.Min)), float(str(row.Max))
        if not math.isfinite(value) or not lower <= value <= upper:
            raise ValueError(f"{name}: select a value within the parameter range")
        sampled.append(value)
    variables = observed_file_names(outputs)
    if variables.empty:
        raise ValueError("Select at least one model output in step 3")
    work = (Path(run_directory).expanduser().resolve() if run_directory is not None else
            Path(working_folder).expanduser().resolve() / "manual_runs" / uuid4().hex[:12])
    parameter_csv = pd.DataFrame([sampled], columns=pd.Index(names)).assign(
        simulation_id=1
    ).to_csv(index=False).encode("utf-8")
    with _calibration_workspace(work, model_dir, overwrite=overwrite):
        manifest = _run_calibration_ensemble(
            model_dir, executable, metadata, working_folder, selection, outputs, work,
            parameter_csv=parameter_csv, constituent_processes=constituent_processes,
        )
        if len(manifest["output_files"]) != len(variables):
            raise RuntimeError("Extracted series do not match the selected outputs")
        series = []
        for item, path in zip(variables.itertuples(index=False, name=None),
                              manifest["output_files"], strict=True):
            number, filename, column, unit, observed_name = item
            label = f"{number}. {variable_name(filename, column)} | {filename}"
            if pd.notna(unit):
                label += f" | {LOCATIONS.get(filename, 'location')} {unit:g}"
            series.append({"label": label, "observed_key": Path(observed_name).stem,
                           "data": pd.read_csv(path, parse_dates=["date"])})
        return {"manifest": manifest, "series": series, "outputs": outputs.copy(),
                "parameter_values": dict(zip(names, sampled, strict=True))}


def _run_calibration_ensemble(
    model_dir, executable, metadata, working_folder, selection, outputs, work: Path,
    *, parameter_csv: bytes | None, count: int = 1, seed: int | None = None,
    workers: int = 1,
    constituent_processes: bool | None = None,
) -> dict:
    """Snapshot GUI inputs and run them through the existing configuration API."""
    from .config import run_swat_from_config

    source = Path(model_dir).expanduser().resolve()
    (work / "parameter_selection.json").write_text(selection_json(selection), encoding="utf-8")
    (work / "output_extraction.json").write_text(selection_json(normalize_outputs(outputs)), encoding="utf-8")
    if parameter_csv is None:
        input_parameters = {"random_LHS": {"n_parameter_sets": count, "seed": seed}}
    else:
        (work / "parameter_sets.csv").write_bytes(parameter_csv)
        input_parameters = {"from_input_file": {"parameter_file": "parameter_sets.csv"}}
    config = {
        "model_dir": str(source), "swat_executable": str(Path(executable).expanduser().resolve()),
        "parameter_metadata": str(Path(metadata).expanduser().resolve()),
        "output_dir": str(work / "results"), "n_workers": workers,
        "input_parameters": input_parameters,
        "parameter_selection": "parameter_selection.json",
        "output_extraction": "output_extraction.json",
    }
    if constituent_processes is not None:
        config["constituent_processes"] = constituent_processes
    document = {"model_run": config}
    # A regenerated model may have its own weather years and setup settings.
    # Prefer the configuration beside the selected model over the parent project.
    setup_config = source.parent / "config.json"
    if not setup_config.is_file():
        setup_config = Path(working_folder).expanduser().resolve() / "config.json"
    if setup_config.is_file():
        saved = read_config(setup_config)
        setup = saved.get("model_setup", saved if "model_run" not in saved else None)
        if setup is not None:
            document["model_setup"] = rebase_setup_paths(setup, setup_config.parent)
    config_file = work / "config.json"
    config_file.write_text(json.dumps(document, indent=2) + "\n", encoding="utf-8")
    return run_swat_from_config(config_file)


def run_automatic_swat(
    model_dir: str | Path, executable: str | Path, metadata: str | Path,
    working_folder: str | Path, selection: pd.DataFrame, outputs: pd.DataFrame,
    observations: dict[str, pd.DataFrame],
    *, run_directory: Path, count: int, seed: int | None, workers: int,
    parameter_csv: bytes | None, overwrite: bool = False,
) -> dict:
    """Run and score an ensemble using a snapshot of the calibration inputs."""
    variables = observed_file_names(outputs)
    expected = [Path(name).stem for name in variables["Observed file name"]]
    if not observations or any(expected.count(stem) != 1 for stem in observations):
        raise ValueError("Load matching observed data in step 4 before running calibration.")
    run_directory = run_directory.expanduser().resolve()
    with _calibration_workspace(run_directory, model_dir, overwrite=overwrite):
        manifest = _run_calibration_ensemble(
            model_dir, executable, metadata, working_folder, selection, outputs, run_directory,
            parameter_csv=parameter_csv, count=count, seed=seed, workers=workers,
        )
        # Keep the scored observations with this run so later uploads cannot change its plot.
        observed_dir = run_directory / "observed"
        observed_dir.mkdir()
        paths = []
        for stem, frame in observations.items():
            path = observed_dir / f"{stem}.csv"
            frame.to_csv(path, index=False)
            paths.append(path)
        performance = calculate_performance_table(paths, manifest)
        if performance is None:
            raise ValueError(f"SWAT completed but scoring failed. Check the outputs in {run_directory}.")
        performance.to_csv(run_directory / "performance.csv", index=False)
        return {"manifest": manifest, "performance": performance, "observed_paths": paths,
                "variables": variables}


def manual_plot_data(result: dict, variable: int, observed: dict | None = None) -> pd.DataFrame:
    """Build long-form traces, including observations outside the simulated dates."""
    selected = result["series"][variable]
    simulated = selected["data"][["date", "value"]].copy()
    simulated["date"] = pd.to_datetime(simulated["date"])
    simulated["series"] = "Simulated"
    traces = [simulated]
    if observed and observed["outputs"].equals(result["outputs"]):
        frame = observed["data"].get(selected["observed_key"])
        if frame is not None:
            frame = frame[["date", "value"]].copy()
            frame["date"] = pd.to_datetime(frame["date"])
            frame["series"] = "Observed"
            traces.append(frame)
    return pd.concat(traces, ignore_index=True).sort_values("date", kind="stable")


def manual_performance_table(result: dict, variable: int, observed: dict | None) -> pd.DataFrame | None:
    """Score paired dates separately for calibration and validation observations.

    Return None when no matching observed file is loaded. Undefined metrics are
    NaN, and an Error explains missing pairs or malformed/duplicate dates.
    """
    selected = result["series"][variable]
    if not observed or not observed["outputs"].equals(result["outputs"]):
        return None
    frame = observed["data"].get(selected["observed_key"])
    if frame is None:
        return None

    metric_names = {"nse": "NSE", "kge": "KGE", "r2": "R²",
                    "rmse": "RMSE", "mae": "MAE", "pbias": "PBIAS (%)"}
    rows = []
    try:
        simulated = selected["data"][["date", "value"]].copy()
        measured = frame[["date", "value", "calibration_or_validation"]].copy()
        for data in (simulated, measured):
            data["date"] = pd.to_datetime(data["date"], errors="raise").dt.normalize()
        if simulated.date.duplicated().any() or measured.date.duplicated().any():
            raise ValueError("Duplicate dates prevent one-to-one pairing")
        measured["calibration_or_validation"] = (
            measured["calibration_or_validation"].astype(str).str.strip().str.lower()
        )
    except (KeyError, TypeError, ValueError) as error:
        return pd.DataFrame([
            {"Period": period, "Paired dates": 0, **dict.fromkeys(metric_names.values(), float("nan")),
             "Error": str(error)}
            for period in ("Calibration", "Validation")
        ])

    for period in ("Calibration", "Validation"):
        period_data = measured.loc[
            measured.calibration_or_validation.eq(period.lower()), ["date", "value"]
        ]
        paired = period_data.merge(simulated, on="date", how="inner", suffixes=("_obs", "_sim"))
        obs = pd.to_numeric(paired.value_obs, errors="coerce")
        sim = pd.to_numeric(paired.value_sim, errors="coerce")
        valid = np.isfinite(obs) & np.isfinite(sim)
        obs, sim = obs.loc[valid].reset_index(drop=True), sim.loc[valid].reset_index(drop=True)
        row = {"Period": period, "Paired dates": len(obs), "Error": ""}
        for key, label in metric_names.items():
            try:
                row[label] = OBJECTIVE_FUNCTIONS[key](obs, sim) if len(obs) else float("nan")
            except (ArithmeticError, ValueError) as error:
                row[label] = float("nan")
                row["Error"] = f"{label}: {error}"
        if not len(obs):
            row["Error"] = "No paired dates with numeric values"
        rows.append(row)
    return pd.DataFrame(rows)
