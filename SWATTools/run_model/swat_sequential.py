"""Sequential classic-SWAT runs with R-SWAT-style output extraction."""

from __future__ import annotations

from datetime import date
from pathlib import Path
import shutil
import subprocess
import sys
from typing import NoReturn

import pandas as pd

from .output_catalogue import validate_outputs
from .observed_file_names import observed_file_names
from .rswat_compat import get_number_output_var, get_rch_number, read_output_file, read_watout_file
from .updated_file_content import apply_parameter_set
from ..compile_model.executable import make_executable


def _stop_output_failure(work: Path, context: str, error: Exception) -> NoReturn:
    """Print and record the failure, then abort without running another set."""
    message = f"SWAT output failed: {context}: {error}. Run stopped."
    print(message, file=sys.stderr, flush=True)
    try:
        with (work / "CurrentSimulationReport.log").open("a", encoding="utf-8") as handle:
            handle.write(message + "\n")
    except OSError as log_error:
        print(f"Could not write failure log: {log_error}", file=sys.stderr, flush=True)
    raise RuntimeError(message) from error


def _extract_output(item, model: Path, simulation_time: dict, from_to_date):
    """Read one extraction row; leave failure reporting to the caller."""
    columns = [value.strip().lower() for value in str(item.column_name).split(",")]
    if str(item.output_file).strip() == "watout.dat":
        dates = pd.date_range(from_to_date[0], from_to_date[1], freq="D")
        series = read_watout_file(model / str(item.output_file), columns, *from_to_date)
        expected = len(columns)
    else:
        parsed_groups = get_rch_number(str(item.location))
        if any(unit < 1 or int(unit) != unit for group in parsed_groups for unit in group):
            raise ValueError(f"Invalid output unit IDs: {item.location}")
        groups = [[int(unit) for unit in group] for group in parsed_groups]
        if len(columns) != len(groups):
            raise ValueError("Each output column must have one unit group")
        series = read_output_file(model / str(item.output_file), columns, groups,
                                  simulation_time=simulation_time, from_to_date=from_to_date)
        expected = sum(map(len, groups))
        code = int(simulation_time["time_step_code"])
        frequency = {0: "MS", 1: "D", 2: "YS"}.get(code)
        if frequency is None:
            raise ValueError(f"Unsupported SWAT IPRINT code: {code}")
        start, end = map(pd.Timestamp, from_to_date)
        if frequency == "MS":
            start, end = start.replace(day=1), end.replace(day=1)
        elif frequency == "YS":
            start, end = start.replace(month=1, day=1), end.replace(month=1, day=1)
        dates = pd.date_range(start, end, freq=frequency)
    if len(series) != expected:
        raise ValueError(f"Extracted {len(series)} series; expected {expected}")
    for index, values in enumerate(series, 1):
        if len(values) != len(dates):
            raise ValueError(f"Series {index} has {len(values)} values; expected {len(dates)} dates")
    return dates, series


def _prepare_hru_output(model: Path, output_extraction: pd.DataFrame) -> None:
    """Enable requested HRUs in the worker copy without changing source inputs."""
    requested = set()
    for item in output_extraction.itertuples(index=False):
        if str(item.output_file).strip() == "output.hru":
            for group in get_rch_number(str(item.location)):
                for unit in group:
                    if unit < 1 or int(unit) != unit:
                        raise ValueError(f"Invalid HRU ID: {unit}")
                    requested.add(int(unit))
    if not requested:
        return
    cio = model / "file.cio"
    lines = cio.read_text(encoding="cp1252").splitlines()
    marker = next((i for i, line in enumerate(lines)
                   if line.strip().lower() == "hru data to be printed:"), None)
    if marker is None or marker + 1 >= len(lines):
        raise ValueError(f"HRU print selection not found in {cio}")
    printed = [int(value) for value in lines[marker + 1].split()]
    if printed and printed[0] <= 0:  # Zero in the first slot means print all HRUs.
        return
    selected = sorted(requested | {unit for unit in printed if unit > 0})
    selected = selected + [0] * (20 - len(selected)) if len(selected) <= 20 else [0] * 20
    lines[marker + 1] = "".join(f"{unit:4d}" for unit in selected)
    cio.write_text("\n".join(lines) + "\n", encoding="cp1252")


def run_swat_sequential(
    working_directory: str | Path,
    swat_executable: str | Path,
    parameter_plan: dict,
    parameter_sets: pd.DataFrame,
    output_extraction: pd.DataFrame,
    simulation_time: dict,
    from_to_date: tuple[date, date],
    *,
    worker_number: int = 1,
    snapshot_directory: str | Path | None = None,
    timeout_seconds: int | None = None,
) -> list[Path]:
    """Run SWAT parameter sets sequentially; no SWAT+ or readOutputScript input.

    ``parameter_sets`` has a simulation_id column followed by sampled values in
    the same order as the plan's parameter range. The worker TxtInOut folder must
    already be a copy of the source model, with the original SWAT executable.
    Supports classic-SWAT watout, reach, subbasin, reservoir and selected-HRU output.
    """
    work = Path(working_directory)
    model = work / f"TxtInOut_{worker_number}"
    executable = Path(swat_executable)
    if not model.is_dir() or not executable.is_file():
        raise FileNotFoundError(model if not model.is_dir() else executable)
    output_extraction = validate_outputs(output_extraction, model)
    local_executable = model / executable.name
    if local_executable.resolve() != executable.resolve():
        shutil.copy2(executable, local_executable)
    make_executable(local_executable)
    if len(parameter_sets.columns) != len(parameter_plan["parameter_range"]) + 1:
        raise ValueError("Parameter set width does not match the update plan")
    try:
        _prepare_hru_output(model, output_extraction)
        expected_outputs = get_number_output_var(output_extraction)["n_output_var"]
    except Exception as error:
        _stop_output_failure(work, f"worker {worker_number}, output preparation", error)

    output_paths = [
        work / f"{Path(name).stem}_worker_{worker_number}.csv"
        for name in observed_file_names(output_extraction)["Observed file name"]
    ]
    for iteration, row in enumerate(parameter_sets.itertuples(index=False, name=None), 1):
        simulation_id, *values = row
        apply_parameter_set(parameter_plan, values, model)
        if snapshot_directory is not None:
            snapshot = Path(snapshot_directory) / f"run_{iteration}"
            snapshot.mkdir(parents=True, exist_ok=True)
            for filename in parameter_plan["files"]:
                shutil.copy2(model / filename, snapshot / filename)
        # Never extract stale results left by a previous simulation or source copy.
        for name in set(output_extraction["output_file"].astype(str)):
            (model / name).unlink(missing_ok=True)
        try:
            result = subprocess.run([str(local_executable)], cwd=model, capture_output=True,
                                    text=True, errors="replace", check=False,
                                    timeout=timeout_seconds)
        except subprocess.TimeoutExpired as error:
            raise RuntimeError(f"SWAT simulation {simulation_id} timed out after "
                               f"{timeout_seconds} seconds") from error
        if result.returncode:
            raise RuntimeError(f"SWAT simulation {simulation_id} failed: {result.stderr[-2000:]}")
        if snapshot_directory is not None:
            snapshot = Path(snapshot_directory) / f"run_{iteration}"
            for name in {"hyd.out", *output_extraction["output_file"].astype(str)}:
                path = model / name
                if path.is_file():
                    try:
                        shutil.copy2(path, snapshot / name)
                    except Exception as error:
                        _stop_output_failure(work, f"worker {worker_number}, simulation {simulation_id}, "
                                             f"snapshotting {path}", error)
        extracted = []
        for row_number, item in enumerate(output_extraction.itertuples(index=False), 1):
            try:
                selected_dates, series = _extract_output(item, model, simulation_time, from_to_date)
            except Exception as error:
                _stop_output_failure(
                    work, f"worker {worker_number}, simulation {simulation_id}, extraction row {row_number}, "
                    f"file {item.output_file}, columns {item.column_name}, units {item.location}", error)
            for values in series:
                extracted.append((selected_dates, values))
        if len(extracted) != expected_outputs:
            _stop_output_failure(work, f"worker {worker_number}, simulation {simulation_id}",
                                 ValueError(f"Extracted {len(extracted)} outputs; expected {expected_outputs}"))
        # Finish extraction before writing, so a failed final row cannot leave
        # apparently successful CSVs for only the earlier output variables.
        for path, (selected_dates, values) in zip(output_paths, extracted, strict=True):
            try:
                pd.DataFrame({
                    "date": selected_dates.strftime("%Y-%m-%d"),
                    "value": values,
                    "parameterset": simulation_id,
                }).to_csv(path, mode="w" if iteration == 1 else "a",
                          header=iteration == 1, index=False)
            except Exception as error:
                _stop_output_failure(work, f"worker {worker_number}, simulation {simulation_id}, "
                                     f"writing {path}", error)
        with (work / "CurrentSimulationReport.log").open("a", encoding="utf-8") as handle:
            handle.write(f"Finished_simulation_number {iteration} out_of {len(parameter_sets)} on_worker {worker_number}\n")
    return output_paths
