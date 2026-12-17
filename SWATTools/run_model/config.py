"""Configuration-driven classic SWAT ensembles, independent of Streamlit."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from datetime import date
import json
import math
from pathlib import Path
import shutil
from uuid import uuid4

import pandas as pd

from . import get_hru_info, get_sim_time, lhs_range, load_swat_param
from .swat_sequential import run_swat_sequential
from .updated_file_content import updated_file_content
from ..config import DEFAULT_CONFIG, read_config_section
from ..compile_model.executable import model_executable

DATA = Path(__file__).resolve().parent.parent / "data"
DEFAULT_RUN_CONFIG = DEFAULT_CONFIG


def _load_run_config(path: Path) -> dict:
    """Read JSON with optional full-line // comments, preserving string values."""
    return read_config_section(path, "model_run")


def _read_parameter_selection(config: dict, resolve_path) -> pd.DataFrame:
    """Load selection rows and validate their names and sampling bounds."""
    columns = ["Parameter", "Change", "Min", "Max", "Subbasin", "Landuse", "Soil", "Slope"]
    if "parameters" in config:
        if config.get("parameter_selection") is not None:
            raise ValueError("Use parameters or parameter_selection, not both")
        if not isinstance(config["parameters"], list):
            raise ValueError("parameters must be a list of selection objects")
        selection = pd.DataFrame(config["parameters"])
        if selection.empty:
            selection = pd.DataFrame(columns=columns)
    else:
        selection = pd.read_csv(resolve_path("parameter_selection", DATA / "selected_parameter_ranges.csv"),
                                keep_default_na=False)
    if set(selection.columns) != set(columns):
        raise ValueError(f"Parameter selection needs columns {columns}")
    selection = selection[columns]
    names = selection.Parameter.astype(str).str.strip().tolist()
    if any(not name for name in names) or len(set(names)) != len(names):
        raise ValueError("Parameter names must be nonempty and unique")
    if "simulation_id" in names:
        raise ValueError("simulation_id is reserved for simulation identifiers")
    selection["Parameter"] = names
    for lower, upper in selection[["Min", "Max"]].itertuples(index=False, name=None):
        if not all(math.isfinite(float(x)) for x in (lower, upper)) or float(lower) > float(upper):
            raise ValueError("Parameter bounds must be finite with Min <= Max")
    return selection


def _prepare_parameter_sets(selection: pd.DataFrame, plan: dict, supplied_sets: Path | None,
                            count: int, seed: int | None) -> pd.DataFrame:
    """Read or generate ordered simulation IDs and values matching the plan."""
    names = selection.Parameter.tolist()
    if supplied_sets is not None:
        # Inspect raw headers: pandas otherwise silently renames duplicate columns.
        with supplied_sets.open(encoding="utf-8-sig", newline="") as handle:
            header = next(csv.reader(handle), [])
        if len(set(header)) != len(header):
            raise ValueError("Parameter-set CSV headers must be unique")
        samples = pd.read_csv(supplied_sets, encoding="utf-8-sig")
        if set(samples.columns) - {"simulation_id"} != set(names):
            raise ValueError(f"parameter_sets headers must match parameter names: {names}; "
                             "optional simulation_id is allowed")
        if samples.empty:
            raise ValueError("parameter_sets must contain at least one row")
        if "simulation_id" not in samples:
            samples.insert(0, "simulation_id", range(1, len(samples) + 1))
        samples = samples[["simulation_id", *names]]
    elif len(selection):
        samples = lhs_range(count, plan["parameter_range"], seed=seed)
        samples = samples[["simulation_id", *[c for c in samples if c != "simulation_id"]]]
        samples.columns = ["simulation_id", *names]
    else:
        samples = pd.DataFrame({"simulation_id": range(1, count + 1)})
    if samples.simulation_id.isna().any() or samples.simulation_id.duplicated().any():
        raise ValueError("simulation_id values must be nonempty and unique")
    for name, (lower, upper) in zip(names, plan["parameter_range"], strict=True):
        values = pd.to_numeric(samples[name], errors="raise")
        if not values.between(lower, upper).all():
            raise ValueError(f"{name} values must be finite and within selection bounds")
        samples[name] = values
    return samples


def _read_output_extraction(config: dict, resolve_path) -> pd.DataFrame:
    """Load requested outputs and reject paths outside the worker model."""
    columns = ["FileType", "FileName", "Column", "Reach"]
    if isinstance(config.get("output_extraction"), list):
        extraction = pd.DataFrame(config["output_extraction"])
        if set(extraction.columns) == set(columns):
            extraction = extraction[columns].fillna("").astype(str)
    else:
        extraction = pd.read_csv(resolve_path("output_extraction", DATA / "default_outputs.csv"),
                                 dtype=str, keep_default_na=False)
    if list(extraction.columns) != columns or extraction.empty:
        raise ValueError("output_extraction needs FileType, FileName, Column, Reach and at least one row")
    for name in extraction.FileName:
        if not name or Path(name).name != name or name in {".", ".."}:
            raise ValueError("Output FileName must be a local filename, not a path")
    allowed = {"watout.dat", "output.rch", "output.sub", "output.hru"}
    if not set(extraction.FileType).issubset(allowed):
        raise ValueError(f"Output FileType must be one of {sorted(allowed)}")
    # These are generated outputs, not arbitrary files to remove before a run.
    if not set(extraction.FileName).issubset(allowed):
        raise ValueError(f"Output FileName must be one of {sorted(allowed)}")
    return extraction


def _evaluation_period(timing: dict) -> tuple[date, date]:
    """Use the complete post-warmup simulation period for extraction."""
    return timing["start_eval"], timing["end_sim"]


def run_swat_from_config(config_file: str | Path = DEFAULT_RUN_CONFIG) -> dict:
    """Run sampled or CSV-supplied parameter sets in isolated worker folders.

    Full-line // comments are accepted. Paths are relative to the config file.
    Inline parameter and extraction tables are supported; ``parameters: []`` runs unchanged
    inputs. Output must be a new directory, outside the source model. Each
    worker runs its assigned parameter sets sequentially; workers run in parallel.
    The source is never edited. Failures raise and leave diagnostic files intact.
    """
    config_file = Path(config_file).resolve()
    config = _load_run_config(config_file)
    fields = {"model_dir", "swat_executable", "output_dir", "input_parameters",
              "n_workers", "timeout_seconds", "parameter_selection", "parameter_metadata",
              "parameters", "output_extraction", "save_snapshots", "constituent_processes", "_comments"}
    if not isinstance(config, dict) or set(config) - fields:
        raise ValueError(f"Configuration must be an object with keys from {sorted(fields)}")

    def path(key, default=None):
        raw = config.get(key)
        if raw is None:
            return default
        if not isinstance(raw, str) or not raw.strip():
            raise ValueError(f"{key} must be a nonempty path string")
        return (config_file.parent / raw).resolve()

    def positive_integer(key, default):
        value = config.get(key, default)
        if type(value) is not int or value < 1:
            raise ValueError(f"{key} must be a positive integer")
        return value

    input_parameters = config.get("input_parameters")
    if not isinstance(input_parameters, dict) or len(input_parameters) != 1:
        raise ValueError("input_parameters must select exactly one input method")
    input_method, input_settings = next(iter(input_parameters.items()))
    if input_method not in {"random_LHS", "from_input_file"} or not isinstance(input_settings, dict):
        raise ValueError("input_parameters must contain random_LHS or from_input_file settings")
    if input_method == "random_LHS":
        if set(input_settings) != {"n_parameter_sets", "seed"}:
            raise ValueError("random_LHS requires n_parameter_sets and seed")
        count = input_settings["n_parameter_sets"]
        if type(count) is not int or count < 1:
            raise ValueError("random_LHS.n_parameter_sets must be a positive integer")
        seed = input_settings["seed"]
        if seed is not None and (type(seed) is not int or seed < 0):
            raise ValueError("random_LHS.seed must be a nonnegative integer or null")
        supplied_sets = None
    else:
        if set(input_settings) != {"parameter_file"}:
            raise ValueError("from_input_file requires parameter_file")
        raw_parameter_file = input_settings["parameter_file"]
        if not isinstance(raw_parameter_file, str) or not raw_parameter_file.strip():
            raise ValueError("from_input_file.parameter_file must be a nonempty path string")
        supplied_sets = (config_file.parent / raw_parameter_file).resolve()
        count = 0
        seed = None
    requested_workers = positive_integer("n_workers", 1)
    timeout = positive_integer("timeout_seconds", 3600)
    snapshots = config.get("save_snapshots", False)
    constituents = config.get("constituent_processes")
    if "constituent_processes" in config and type(constituents) is not bool:
        raise ValueError("constituent_processes must be true or false")
    if type(snapshots) is not bool:
        raise ValueError("save_snapshots must be true or false")
    source = path("model_dir")
    if source is None or not (source / "file.cio").is_file():
        raise FileNotFoundError(f"model_dir must contain a prepared SWAT model (file.cio): {source}")
    executable = path("swat_executable", model_executable(source))
    if not executable.is_file():
        raise FileNotFoundError(executable)
    work = path("output_dir", Path.cwd() / "swat-output" / f"ensemble_{uuid4().hex[:12]}")
    if work == source or work.is_relative_to(source):
        raise ValueError("output_dir must be outside model_dir")
    if work.exists():
        raise FileExistsError(f"Choose a new output_dir: {work}")

    selection = _read_parameter_selection(config, path)
    plan = updated_file_content(get_hru_info(source), selection,
                                load_swat_param(path("parameter_metadata")), source)
    matched = {change["parameter_index"] for changes in plan["files"].values() for change in changes}
    if matched != set(range(len(selection))):
        raise ValueError("Parameter selection does not match model files")
    samples = _prepare_parameter_sets(selection, plan, supplied_sets, count, seed)
    count = len(samples)
    workers = min(requested_workers, count)
    extraction = _read_output_extraction(config, path)
    timing = get_sim_time(source)
    period = _evaluation_period(timing)

    # mkdir is exclusive: concurrent requests cannot overwrite one another.
    work.mkdir(parents=True)
    samples.to_csv(work / "parameter_sets.csv", index=False)
    selection.to_csv(work / "parameter_selection.csv", index=False)
    extraction.to_csv(work / "output_extraction.csv", index=False)
    manifest = {"completed": False, "config_file": str(config_file), "settings": config,
                "model_dir": str(source), "swat_executable": str(executable),
                "output_dir": str(work), "n_parameter_sets": count, "n_workers": workers,
                "model_folders": [str(work / f"TxtInOut_{i}") for i in range(1, workers + 1)],
                "seed": seed, "timeout_seconds": timeout,
                "parameter_sets_source": str(supplied_sets) if supplied_sets else "latin_hypercube",
                "evaluation_period": [d.isoformat() for d in period]}

    def save_manifest():
        (work / "run_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    save_manifest()

    def run_worker(number):
        model = work / f"TxtInOut_{number}"
        shutil.copytree(source, model)
        # SWAT defaults to full processing without a control file. Preserve
        # the source setting when the caller supplied no override.
        control = model / "process_control.cfg"
        if constituents is True:
            control.unlink(missing_ok=True)
        elif constituents is False:
            control.write_text("constituent_processes = false\n", encoding="ascii")
        batch = samples.iloc[number - 1::workers]
        return run_swat_sequential(
            work, executable, plan, batch, extraction, timing, period,
            worker_number=number, timeout_seconds=timeout,
            snapshot_directory=work / "snapshots" / f"worker_{number}" if snapshots else None)

    try:
        with ThreadPoolExecutor(max_workers=workers, thread_name_prefix="swat-ensemble") as pool:
            outputs = list(pool.map(run_worker, range(1, workers + 1)))
        manifest.update(completed=True, output_files=[str(p) for paths in outputs for p in paths])
    except Exception as error:
        manifest["error"] = str(error)
        raise
    finally:
        save_manifest()
    return manifest


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=DEFAULT_RUN_CONFIG)
    args = parser.parse_args()
    print(json.dumps(run_swat_from_config(args.config), indent=2))


if __name__ == "__main__":
    main()
