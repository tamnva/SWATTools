"""Python equivalents of reusable R-SWAT helpers for classic SWAT projects.

These helpers use pathlib, structured records, and deterministic ordering while
keeping familiar snake_case names. Shiny UI and SWAT+-specific workflows are
intentionally outside this module.
"""
from __future__ import annotations

import re
import shutil
from pathlib import Path
from typing import Iterable, Sequence
from datetime import date

import pandas as pd
import numpy as np

from .get_hru_info import get_hru_info
from .output_catalogue import LOCATIONS, RESERVOIR_FILES, normalize_outputs, output_columns, print_frequency


PACKAGE_DATA = Path(__file__).resolve().parent.parent / "data" / "default_data"
DEFAULT_SWAT_PARAM = PACKAGE_DATA / "default_swat_parameters.csv"


def get_info_hru_header(header: str) -> dict[str, int | str]:
    """Parse subbasin, HRU, land-use, soil, and slope metadata from a .hru header."""
    match = re.search(
        r"Subbasin:\s*(\d+).*?HRU:\s*(\d+)\s+Luse:\s*(\S+)\s+Soil:\s*(\S+)\s+Slope:\s*(\S+)",
        header, re.IGNORECASE,
    )
    if not match:
        raise ValueError(f"Not a recognized SWAT HRU header: {header!r}")
    sub, hru, land, soil, slope = match.groups()
    return {"sub": int(sub), "hru": int(hru), "soil": soil, "lu": land, "slope": slope}


def hru_subset(hru_info: pd.DataFrame, criteria: dict[str, Iterable]) -> list[str]:
    """Filter HRU metadata; omitted keys or a value containing ``All`` do not filter."""
    selected = hru_info
    aliases = {"lu": "land_use", "soil": "soil_type", "slope": "slope",
               "sub": "subbasin_number"}
    for key, column in aliases.items():
        values = criteria.get(key)
        if values is None:
            continue
        values = [values] if isinstance(values, (str, int, float)) else list(values)
        if "All" not in values:
            if column == "subbasin_number":
                values = [int(value) for value in values]
            selected = selected[selected[column].isin(values)]
    file_column = ("filename" if "filename" in selected else
                   "file_name" if "file_name" in selected else "file")
    return selected[file_column].astype(str).tolist()


def get_rch_number(text: str) -> list[list[float]]:
    """Parse comma-separated reach groups separated by ``*``."""
    if not text.strip():
        return []
    return [[float(token) for token in group.split(",") if token.strip()]
            for group in text.split("*")]


def read_file_content(directory: str | Path, files: Sequence[str]) -> list[list[str]]:
    """Read text files as line lists, preserving line content without newlines."""
    root = Path(directory)
    return [(root / name).read_text(encoding="utf-8-sig", errors="replace").splitlines()
            for name in files]


def read_file_cio(path: str | Path) -> list[str]:
    """Read a classic-SWAT ``file.cio`` and return its lines without newlines."""
    path = Path(path)
    cio = path if path.is_file() else path / "file.cio"
    if not cio.is_file():
        raise FileNotFoundError(cio)
    lines = cio.read_text(encoding="cp1252", errors="replace").splitlines()
    if len(lines) < 60:
        raise ValueError(f"file.cio has fewer than 60 lines: {cio}")
    return lines


def prepare_swat_parameter_value(values) -> list[list[float]]:
    """Normalize one or more parameter vectors and prepend batch-local IDs."""
    frame = pd.DataFrame(values)
    if frame.ndim != 2:
        raise ValueError("Parameter values must be a vector or 2D array")
    return [[float(index), *map(float, row)] for index, row in enumerate(frame.to_numpy(), 1)]


def get_param_range(selection: pd.DataFrame) -> list[tuple[float, float]]:
    """Return lower/upper bounds from the third and fourth selection columns."""
    if selection.shape[1] < 4:
        raise ValueError("Parameter selection needs at least four columns")
    return list(selection.iloc[:, 2:4].astype(float).itertuples(index=False, name=None))


def load_swat_param(path: str | Path | None = None) -> pd.DataFrame:
    """Load classic-SWAT parameter metadata from CSV or legacy text format."""
    path = Path(path) if path is not None else DEFAULT_SWAT_PARAM
    columns = ["parameter", "line_number", "start_position", "end_position",
               "precision", "absolute_min", "absolute_max"]
    if path.suffix.lower() == ".csv":
        frame = pd.read_csv(path)
        if list(frame.columns) != columns:
            raise ValueError(f"Unexpected SWAT parameter columns in {path}")
        return frame
    rows = []
    for line in path.read_text(encoding="utf-8-sig").splitlines():
        line = line.strip()
        if not line or line.startswith("!"):
            continue
        fields = line.split()
        if len(fields) != 7:
            raise ValueError(f"Expected seven fields in SWAT parameter row: {line}")
        name, *numbers = fields
        rows.append([name, *[int(v) for v in numbers[:4]], *[float(v) for v in numbers[4:]]])
    return pd.DataFrame(rows, columns=columns)


def get_sim_time(path: str | Path) -> dict:
    """Read classic SWAT simulation dates and timestep from ``file.cio``."""
    lines = read_file_cio(path)
    def field(index: int) -> int:
        return int(lines[index - 1][:17].strip())
    start = date(field(9), 1, 1).toordinal() + field(10) - 1
    end = date(field(9) + field(8) - 1, 1, 1).toordinal() + field(11) - 1
    # R-SWAT's NYSKIP is CIO line 60; IPRINT is line 59.
    eval_date = (date.fromordinal(start) if field(60) == 0 else date(field(9) + field(60), 1, 1))
    # readfile.f90 overrides IPRINT when calendar output is enabled.
    calendar = len(lines) >= 85 and lines[84].partition("|")[0].strip() == "1"
    return {"start_sim": date.fromordinal(start), "start_eval": eval_date,
            "end_sim": date.fromordinal(end), "time_step_code": 1 if calendar else field(59)}


def copy_all_except(source: str | Path, destination: str | Path, exclude: Iterable[str]) -> Path:
    """Copy a directory tree while omitting named files/directories."""
    source, destination = Path(source), Path(destination)
    excluded = set(exclude)
    shutil.copytree(source, destination, dirs_exist_ok=True,
                    ignore=lambda _path, names: [n for n in names if n in excluded])
    return destination


def split_parameter_sets(values, n_workers: int) -> list:
    """Split parameter rows into balanced, ordered worker batches."""
    if n_workers < 1:
        raise ValueError("n_workers must be positive")
    rows = list(values)
    q, remainder = divmod(len(rows), n_workers)
    batches, start = [], 0
    for worker in range(n_workers):
        stop = start + q + (worker == n_workers - 1) * remainder
        batches.append(rows[start:stop])
        start = stop
    return batches


def lhs_range(n_samples: int, parameter_range, seed: int | None = None) -> pd.DataFrame:
    """Latin-hypercube sample a rows-by-two min/max range table."""
    import numpy as np
    bounds = np.asarray(parameter_range, dtype=float)
    if bounds.ndim != 2 or bounds.shape[1] != 2 or n_samples < 1:
        raise ValueError("parameter_range must be n_parameters × 2 and n_samples positive")
    rng = np.random.default_rng(seed)
    unit = np.column_stack([rng.permutation((np.arange(n_samples) + rng.random(n_samples)) / n_samples)
                            for _ in range(len(bounds))])
    values = bounds[:, 0] + unit * (bounds[:, 1] - bounds[:, 0])
    return pd.DataFrame(values, columns=[f"parameter_{i}" for i in range(1, len(bounds) + 1)]).assign(simulation_id=np.arange(1, n_samples + 1))


def per_criteria(observed: Sequence[float], simulated: Sequence[float]) -> dict[str, float]:
    """Return R-SWAT's NSE, KGE, R², RMSE and absolute bias criteria."""
    from .objectives import kge, nse, r_squared, rmse
    import numpy as np
    obs, sim = np.asarray(observed, float), np.asarray(simulated, float)
    if obs.shape != sim.shape:
        raise ValueError("observed and simulated series must have equal lengths")
    valid = np.isfinite(obs)
    if not valid.any():
        return dict.fromkeys(("NSE", "KGE", "R2", "RMSE", "aBIAS"), float("nan"))
    obs, sim = obs[valid], sim[valid]
    return {"NSE": nse(obs, sim), "KGE": kge(obs, sim), "R2": r_squared(obs, sim),
            "RMSE": rmse(obs, sim), "aBIAS": abs((obs.sum() - sim.sum()) / obs.sum()) if obs.sum() else float("nan")}


def validate_behavioral_threshold(threshold: float, objective_values: Sequence[float]) -> bool:
    """Check threshold is within the finite objective-value range."""
    vals = [float(v) for v in objective_values if pd.notna(v)]
    return bool(vals) and min(vals) <= float(threshold) <= max(vals)


def glue(percentiles: Sequence[float], values: Sequence[float], weights: Sequence[float]):
    """Return weighted empirical-CDF quantiles (positive weights only)."""
    import numpy as np
    x, w = np.asarray(values, float), np.asarray(weights, float)
    p = np.asarray(percentiles, float)
    if x.size != w.size or np.any((p < 0) | (p > 1)):
        raise ValueError("values/weights must align and percentiles must be in [0, 1]")
    valid = np.isfinite(x) & np.isfinite(w) & (w > 0)
    if not valid.any():
        return np.full(p.shape, np.nan)
    order = np.argsort(x[valid]); sx, sw = x[valid][order], w[valid][order]
    cdf = np.cumsum(sw) / sw.sum()
    return sx[np.clip(np.searchsorted(cdf, p, side="left"), 0, len(sx) - 1)]


def pr_factor(observed: Sequence[float], lower: Sequence[float], upper: Sequence[float]) -> tuple[float, float]:
    """Calculate prediction P-factor and normalized R-factor."""
    import numpy as np
    obs, low, high = map(lambda x: np.asarray(x, dtype=float), (observed, lower, upper))
    if not (obs.shape == low.shape == high.shape):
        raise ValueError("observed and uncertainty bounds must have equal lengths")
    valid = np.isfinite(obs)
    if not valid.any():
        return float("nan"), float("nan")
    obs, low, high = obs[valid], low[valid], high[valid]
    return float(np.mean((obs >= low) & (obs <= high))), float(np.mean(high - low) / np.std(obs, ddof=1)) if len(obs) > 1 and np.std(obs, ddof=1) else float("nan")


def read_all_out_var(working_folder: str | Path, num_timesteps: Sequence[int]) -> list[pd.DataFrame]:
    """Collect per-worker output-variable text files into timestep × run tables."""
    root = Path(working_folder) / "Output"
    cores = sorted(root.glob("Core_*"), key=lambda p: int(p.name.split("_")[-1]))
    result = []
    for index, nsteps in enumerate(num_timesteps, 1):
        columns = []
        for core in cores:
            path = core / f"output_variable_{index}.txt"
            if not path.is_file():
                continue
            data = pd.to_numeric(pd.read_csv(path, header=None, sep=r"\s+").iloc[:, 0], errors="coerce").dropna().to_numpy()
            if len(data) != nsteps + 1:
                raise ValueError(f"{path} has {len(data)} values; expected {nsteps + 1}")
            columns.append(data[1:])
        result.append(pd.DataFrame(dict(enumerate(columns, 1))))
    return result


def update_swat_parameter_file(txtinout_folder: str | Path, parameter_file: str | Path,
                               parameter_values: dict[str, float]) -> dict[str, int]:
    """Apply named SWAT parameter values using swatParam.txt fixed-column metadata."""
    root = Path(txtinout_folder)
    if not root.is_dir():
        raise FileNotFoundError(root)
    metadata = load_swat_param(parameter_file).set_index("parameter")
    counts = {}
    for name, value in parameter_values.items():
        if name not in metadata.index:
            raise KeyError(f"Parameter absent from metadata: {name}")
        meta = metadata.loc[name]
        value = float(value)
        if not meta.absolute_min <= value <= meta.absolute_max:
            raise ValueError(f"{name}={value} outside absolute bounds")
        line_index, start, end = int(meta.line_number) - 1, int(meta.start_position) - 1, int(meta.end_position)
        extension = name.split(".")[-1]
        changed = 0
        for path in sorted(root.glob(f"*.{extension}")):
            lines = path.read_text(encoding="cp1252", errors="replace").splitlines()
            if line_index >= len(lines) or end > len(lines[line_index]):
                continue
            width = end - start
            formatted = f"{value:.{int(meta.precision)}f}"
            if len(formatted) > width:
                raise ValueError(f"Formatted {name} value exceeds field width {width}")
            line = lines[line_index]
            lines[line_index] = line[:start] + formatted.rjust(width) + line[end:]
            path.write_text("\n".join(lines) + "\n", encoding="cp1252", newline="")
            changed += 1
        counts[name] = changed
    return counts


def sort_observed_data_file(files: Sequence[str]) -> list[str]:
    """Order observed filenames by numeric ``obs_var_N.csv`` suffix."""
    def key(name: str):
        match = re.search(r"obs_var_(\d+)\.csv$", str(name), re.IGNORECASE)
        return (0, int(match.group(1))) if match else (1, str(name))
    return sorted(map(str, files), key=key)


def behavioral_simulations(objectives: Sequence[float], parameter_values: pd.DataFrame,
                            simulation_data: pd.DataFrame, threshold: float,
                            *, maximize: bool = True) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Select simulations passing an objective threshold and return params/series."""
    values = pd.Series(objectives, index=parameter_values.index)
    mask = values >= threshold if maximize else values <= threshold
    ids = values.index[mask]
    return parameter_values.loc[ids].copy(), simulation_data.loc[:, ids].copy()


def prepare_worker_folders(working_directory: str | Path, txtinout: str | Path,
                           n_workers: int, excluded_files: Iterable[str] = (),
                           executable: str | Path | None = None, *, first_run: bool = True) -> list[Path]:
    """Prepare isolated classic-SWAT TxtInOut copies for parallel worker runs."""
    if n_workers < 1:
        raise ValueError("n_workers must be positive")
    work, source = Path(working_directory), Path(txtinout)
    if not source.is_dir():
        raise FileNotFoundError(source)
    if first_run:
        for folder in work.glob("TxtInOut_*"):
            if folder.is_dir():
                shutil.rmtree(folder)
        output = work / "Output"
        if output.exists():
            shutil.rmtree(output)
        output.mkdir(parents=True)
    work.mkdir(parents=True, exist_ok=True)
    results = []
    for worker in range(1, n_workers + 1):
        dest = work / f"TxtInOut_{worker}"
        if first_run:
            dest.mkdir()
        elif not dest.is_dir():
            raise FileNotFoundError(dest)
        if first_run:
            skip = set(excluded_files)
            shutil.copytree(source, dest, dirs_exist_ok=True,
                            ignore=lambda _path, names: [n for n in names if n in skip])
        if executable is not None:
            exe = Path(executable)
            if not exe.is_file():
                raise FileNotFoundError(exe)
            target_exe = dest / exe.name
            if target_exe.exists():
                target_exe.unlink()
            shutil.copy2(exe, target_exe)
        results.append(dest)
    return results


def run_swat_workers(folders: Sequence[str | Path], *, timeout_seconds: int = 3600,
                     max_workers: int | None = None) -> list[subprocess.CompletedProcess]:
    """Run each worker's local swat.exe concurrently and return process results."""
    from concurrent.futures import ThreadPoolExecutor
    def run(folder):
        folder = Path(folder)
        exe = folder / "swat.exe"
        if not exe.is_file():
            raise FileNotFoundError(exe)
        result = subprocess.run([str(exe)], cwd=folder, capture_output=True,
                                text=True, timeout=timeout_seconds, check=False)
        if result.returncode:
            raise RuntimeError(f"SWAT failed in {folder} ({result.returncode}): {result.stderr[-2000:]}")
        return result
    with ThreadPoolExecutor(max_workers=max_workers or len(folders)) as pool:
        return list(pool.map(run, folders))


def get_parameter_values(parameter_groups, parameter_values):
    """Replace 1-based parameter indices in grouped index lists with values."""
    return [[parameter_values[int(index) - 1] for index in group] for group in parameter_groups]


def _observed_period_mask(frame: pd.DataFrame, flag: str) -> pd.Series:
    """Match calibration/validation labels without depending on their case."""
    requested = str(flag).strip().lower()
    labels = frame.iloc[:, 2].astype(str).str.strip().str.lower()
    return labels.eq(requested)


def observed_to_list(observed_data: Sequence[pd.DataFrame], flag: str) -> list[pd.Series]:
    """Select observed series matching a calibration or validation flag."""
    return [frame.loc[_observed_period_mask(frame, flag)].iloc[:, 1].reset_index(drop=True)
            for frame in observed_data]


def sim_to_list(simulation_data: Sequence[pd.DataFrame], simulation_index: int,
                observed_data: Sequence[pd.DataFrame], flag: str) -> list[pd.Series]:
    """Select simulated series at observed calibration/validation flag rows."""
    if len(simulation_data) != len(observed_data):
        raise ValueError("simulation and observation collections must have equal lengths")
    return [sim.iloc[_observed_period_mask(obs, flag).to_numpy(), simulation_index]
            .reset_index(drop=True) for sim, obs in zip(simulation_data, observed_data)]


def yearly_output_locations(time_series: Sequence, n_units: int) -> list[int]:
    """Return zero-based positions of annual summary rows in SWAT daily output."""
    if n_units < 1:
        raise ValueError("n_units must be positive")
    dates = pd.to_datetime(time_series)
    return [int(i * n_units + 1 + year_index * n_units + j)
            for year_index, i in enumerate(np.flatnonzero(dates.month == 12))
            for j in range(n_units)]


def get_number_output_var(output_extraction: pd.DataFrame) -> dict:
    """Count classic-SWAT extracted series and flag custom-reader outputs."""
    count, flags = 0, []
    for kind, column, location in normalize_outputs(output_extraction).itertuples(index=False, name=None):
        if kind == "watout.dat":
            n = len(column.split(","))
            flags.extend([False] * n); count += n
        elif kind in LOCATIONS:
            cols = column.strip()
            reaches = location.strip()
            if cols and reaches:
                n = sum(map(len, get_rch_number(reaches)))
                flags.extend([False] * n); count += n
        elif kind == "userReadSwatOutput":
            n = int(column); flags.extend([True] * n); count += n
        else:
            raise ValueError(f"Unsupported classic SWAT output type: {kind}")
    return {"n_output_var": count, "user_read_swat_output": flags}


def read_swat_table(path: str | Path, *, skip_rows: int = 9,
                    time_step: int | None = None) -> pd.DataFrame:
    """Read classic SWAT whitespace output tables, retaining numeric columns."""
    path = Path(path)
    separator = r"\s+"
    # BIGSUB and HRU use adjacent i4,e10.5 fields. A full-width area
    # starts with a decimal point immediately after the day/month.
    boundary = {"output.sub": 25, "output.hru": 34}.get(path.name.lower())
    if boundary:
        separator += rf"|(?<=^.{{{boundary}}})(?=\.\d{{5}}[Ee][+-]\d{{2}})"
    # writea prints four-digit years; writeaa prints years averaged as f4.1/f5.1.
    # Keep the decimal point: a final "8.0" is not month 8.
    period = 5 if path.suffix.lower() == ".hru" else 3
    summaries = time_step in (0, 2) and path.suffix.lower() in {".rch", ".sub", ".hru"}
    frame = pd.read_csv(path, sep=separator, header=None, skiprows=skip_rows, engine="python",
                        dtype={period: str} if summaries else None)
    if summaries:
        tokens = frame.iloc[:, period]
        annual = tokens.str.fullmatch(r"\d{4}", na=False)
        monthly = tokens.str.fullmatch(r"0?[1-9]|1[0-2]", na=False)
        average = tokens.str.fullmatch(r"\d*\.\d+", na=False)
        if not (annual | monthly | average).all():
            raise ValueError(f"Unrecognized SWAT reporting period in {path}")
        frame = frame.loc[monthly if time_step == 0 else annual].reset_index(drop=True)
    return frame


def _selected_table(path, columns, skip_rows, time_step=None):
    frame = read_swat_table(path, skip_rows=skip_rows, time_step=time_step)
    names = [str(column).strip().lower() for column in columns]
    if any(not name.isdecimal() for name in names):
        headers = output_columns(Path(path))
        if len(headers) != frame.shape[1]:
            raise ValueError(f"{path}: expected {len(headers)} fields from the lookup table "
                             f"and file.cio, found {frame.shape[1]}")
        frame.columns = headers
        for name in names:
            if not name.isdecimal() and (not name or headers.count(name) != 1):
                raise ValueError(f"{name!r} missing or ambiguous in {Path(path).name}; check file.cio")
    return frame, names


def _series(frame: pd.DataFrame, name: str) -> pd.Series:
    # Only legacy configurations request positional columns.
    values = frame.iloc[:, int(name) - 1] if name.isdecimal() else frame[name]
    return values.reset_index(drop=True)


def read_watout_file(path: str | Path, columns: Sequence[int | str], start: date,
                     end: date, *, skip_rows: int = 6) -> list[pd.Series]:
    """Read named or legacy one-based fields of daily watout.dat."""
    frame, names = _selected_table(path, columns, skip_rows)
    dates = pd.date_range(start, end, freq="D")
    if len(frame) == len(dates) + (date.fromisoformat(str(start)).timetuple().tm_yday - 1):
        frame = frame.iloc[-len(dates):]
    if len(frame) != len(dates):
        raise ValueError(f"watout rows ({len(frame)}) do not align with {len(dates)} requested days")
    return [_series(frame, name) for name in names]


def _reservoir_series(path: Path, columns: Sequence[int | str], groups: Sequence[Sequence[int]],
                      skip_rows: int, step: int | None, timing: dict | None,
                      period: tuple[date, date] | None) -> list[pd.Series]:
    """Read routres/writem/writea records without assuming all reservoirs start together."""
    names = output_columns(path)
    has_year = names[-1] == "project_year"
    if has_year:
        names.pop()
    # RES, i8, 1x+i4, 41e12.4, optional 1x+i4 year. Full-width fields can touch.
    frame = pd.read_fwf(path, skiprows=skip_rows, widths=[6, 8, 5, *([12] * 41), 5],
                        names=[*names, "project_year"], encoding="cp1252")
    if frame.empty or not frame.record.eq("RES").all():
        raise ValueError(f"No valid reservoir records in {path}")
    if step == 0:
        frame = frame.loc[frame.mon.between(1, 12)]
    elif step == 2:
        frame = frame.loc[frame.mon.between(1000, 9999)]
    if len(columns) != len(groups):
        raise ValueError("Each output column must have one unit group")
    if timing is not None and period is not None:
        from SWATTools.model_setup.reservoir_scenario import read_project

        project = read_project(path.parent)
        if step not in (0, 1, 2):
            raise ValueError(f"Unsupported reservoir IPRINT code: {step}")
        frequency = {0: "M", 1: "D", 2: "Y"}[step]
        requested = pd.period_range(*period, freq=frequency)
    result = []
    for column, units in zip(columns, groups, strict=True):
        name = str(column).strip().lower()
        for unit in units:
            rows = frame.loc[frame.res == unit]
            if rows.empty:
                raise ValueError(f"Reservoir {unit} not printed in {path}")
            if not name.isdecimal() and name not in rows:
                raise ValueError(f"{name!r} missing in {path.name}")
            values = pd.to_numeric(_series(rows, name), errors="raise")
            if not np.isfinite(values).all():
                raise ValueError(f"Invalid {name} for reservoir {unit} in {path}")
            if timing is not None and period is not None:
                # SWAT omits records before MORES/IYRES, not zero storage.
                inputs = project.files[unit].read_bytes().splitlines()
                month, year = (int(line.split(b"|")[0]) for line in inputs[2:4])
                start = timing["start_eval"]
                if year >= start.year:
                    start = max(start, date(year, max(1, month), 1))
                active = pd.period_range(start, timing["end_sim"], freq=frequency)
                tokens = active.day_of_year if step == 1 else active.month if step == 0 else active.year
                years = rows.project_year
                if (not np.array_equal(rows.mon, tokens) or
                        ((has_year or years.notna().any()) and not np.array_equal(years, active.year))):
                    raise ValueError(f"Incomplete or misdated series for reservoir {unit} in {path}")
                values.index = active
                values = values.reindex(requested).reset_index(drop=True)
            result.append(values)
    return result


def read_output_file(path: str | Path, columns: Sequence[int | str], unit_groups: Sequence[Sequence[int]],
                     *, simulation_time: dict | None = None,
                     from_to_date: tuple[date, date] | None = None,
                     skip_rows: int = 9) -> list[pd.Series]:
    """Extract selected reach, subbasin, HRU or reservoir columns for requested unit IDs.

    SWAT output is time-major with units in fixed order; ``unit_groups`` holds
    one-based IDs per requested variable, matching R-SWAT's extraction table.
    With simulation timing, exclude summaries outside the requested frequency.
    """
    step = (int(simulation_time["time_step_code"]) if simulation_time is not None
            else print_frequency(Path(path)))
    if Path(path).name.lower() in RESERVOIR_FILES:
        return _reservoir_series(Path(path), columns, unit_groups, skip_rows, step, simulation_time, from_to_date)
    frame, names = _selected_table(path, columns, skip_rows, step)
    unit_ids = pd.to_numeric(frame.iloc[:, 1], errors="raise")
    available_units = set(unit_ids.astype(int))
    n_units = len(available_units)
    if n_units < 1:
        raise ValueError(f"No SWAT units found in {path}")
    if len(columns) != len(unit_groups):
        raise ValueError("Each output column must have one unit group")
    for units in unit_groups:
        for unit in units:
            if int(unit) != unit or int(unit) not in available_units:
                raise ValueError(f"Unit {unit} not printed in {path}; available units: {sorted(available_units)}")
    if simulation_time is not None and from_to_date is not None:
        code = int(simulation_time["time_step_code"])
        if code == 1:
            frequency = "D"
            start = pd.Timestamp(simulation_time["start_eval"])
            requested_start = pd.Timestamp(from_to_date[0])
            requested_end = pd.Timestamp(from_to_date[1])
        elif code == 0:
            frequency = "MS"
            start = pd.Timestamp(simulation_time["start_eval"]).replace(day=1)
            requested_start = pd.Timestamp(from_to_date[0]).replace(day=1)
            requested_end = pd.Timestamp(from_to_date[1]).replace(day=1)
        elif code == 2:
            frequency = "YS"
            start = pd.Timestamp(simulation_time["start_eval"]).replace(month=1, day=1)
            requested_start = pd.Timestamp(from_to_date[0]).replace(month=1, day=1)
            requested_end = pd.Timestamp(from_to_date[1]).replace(month=1, day=1)
        else:
            raise ValueError(f"Unsupported SWAT IPRINT code: {code}")
        dates = pd.date_range(start, pd.Timestamp(simulation_time["end_sim"]), freq=frequency)
        if len(frame) != n_units * len(dates):
            if code == 1:
                dates = pd.date_range(pd.Timestamp(simulation_time["start_sim"]),
                                     pd.Timestamp(simulation_time["end_sim"]), freq=frequency)
            elif code == 0:
                dates = pd.date_range(pd.Timestamp(simulation_time["start_sim"]).replace(day=1),
                                     pd.Timestamp(simulation_time["end_sim"]).replace(day=1), freq=frequency)
            else:
                dates = pd.date_range(pd.Timestamp(simulation_time["start_sim"]).replace(month=1, day=1),
                                     pd.Timestamp(simulation_time["end_sim"]).replace(month=1, day=1), freq=frequency)
        if len(frame) != n_units * len(dates):
            raise ValueError(f"{path} has {len(frame)} rows; expected {n_units * len(dates)} for IPRINT={code}")
        first = dates.get_loc(requested_start)
        last = dates.get_loc(requested_end)
        frame = frame.iloc[first * n_units:(last + 1) * n_units].reset_index(drop=True)
    result = []
    for column, units in zip(names, unit_groups):
        for unit in units:
            # Selected HRU output can contain IDs such as 1 and 20, not 1..N.
            selected = frame.loc[pd.to_numeric(frame.iloc[:, 1]) == int(unit)]
            if len(selected) != len(frame) // n_units:
                raise ValueError(f"Unit {unit} has an incomplete time series in {path}")
            result.append(_series(selected, column))
    return result


def save_simulation_outputs(output_directory: str | Path, simulation_number: int,
                            series: Sequence[Sequence], *, first_run: bool = False) -> list[Path]:
    """Append simulation ID and values to output_variable_N.txt files."""
    root = Path(output_directory)
    root.mkdir(parents=True, exist_ok=True)
    paths = []
    for index, values in enumerate(series, 1):
        path = root / f"output_variable_{index}.txt"
        mode = "w" if first_run else "a"
        with path.open(mode, encoding="utf-8", newline="") as handle:
            handle.write(f"{simulation_number}\n")
            for value in values:
                handle.write(f"{value}\n")
        paths.append(path)
    return paths


def behavioral_indices(objectives: Sequence[float], threshold: float,
                        *, maximize: bool = True) -> list[int]:
    """Return zero-based simulation positions satisfying a behavioral threshold."""
    values = np.asarray(objectives, dtype=float)
    return np.flatnonzero(values >= threshold if maximize else values <= threshold).tolist()


def behavioral_uncertainty(objectives: Sequence[float], simulations, parameter_values,
                           threshold: float, *, objective_name: str = "NSE",
                           maximize: bool = True, likelihood_weights=None) -> dict:
    """Select behavioral runs and calculate median/95% uncertainty per timestep."""
    import numpy as np
    sims = np.asarray(simulations, dtype=float)
    if sims.ndim != 2 or sims.shape[1] != len(objectives):
        raise ValueError("simulations must be timestep-by-run and align with objectives")
    ids = behavioral_indices(objectives, threshold, maximize=maximize)
    if not ids:
        raise ValueError("No simulations meet the behavioral threshold")
    selected = sims[:, ids]
    if likelihood_weights is None:
        quantiles = np.nanquantile(selected, [0.025, 0.5, 0.975], axis=1).T
    else:
        weights = np.asarray(likelihood_weights, dtype=float)[ids]
        if np.any(weights < 0) or not np.isfinite(weights).all() or weights.sum() <= 0:
            raise ValueError("behavioral likelihood weights must be finite and positive in total")
        quantiles = np.column_stack([glue([0.025, 0.5, 0.975], row, weights) for row in selected]).T
    params = parameter_values.iloc[ids].copy() if hasattr(parameter_values, "iloc") else np.asarray(parameter_values)[ids]
    return {"indices": ids, "parameters": params, "lower": quantiles[:, 0],
            "median": quantiles[:, 1], "upper": quantiles[:, 2],
            "objective_name": objective_name}


def calibration_objectives(parameter_values: pd.DataFrame, observed_data: Sequence[pd.DataFrame],
                           working_directory: str | Path, *, objective: str = "NSE") -> dict:
    """Score worker-written output_variable_N files for calibration and validation periods.

    Each observed dataframe uses columns [date, observed, flag]; each simulation
    output file stores simulation ID followed by its values for each run.
    """
    from .objectives import calculate_objective
    root = Path(working_directory) / "Output"
    n_runs = len(parameter_values)
    per_cali, per_valid, all_sim = [], [], []
    obj_cali = np.zeros(n_runs); obj_valid = np.zeros(n_runs)
    for var_index, observed in enumerate(observed_data, 1):
        file_paths = sorted(root.glob(f"Core_*/output_variable_{var_index}.txt"),
                            key=lambda p: int(p.parent.name.split("_")[-1]))
        values = []
        for path in file_paths:
            raw = pd.to_numeric(pd.read_csv(path, header=None, sep=r"\s+").iloc[:, 0], errors="coerce").dropna().to_numpy()
            stride = len(observed) + 1
            if len(raw) % stride:
                raise ValueError(f"Simulation output length does not match observations: {path}")
            values.extend(raw.reshape(-1, stride)[:, 1:])
        if len(values) != n_runs:
            raise ValueError(f"Expected {n_runs} simulations for variable {var_index}, got {len(values)}")
        sim_table = np.asarray(values, dtype=float)
        all_sim.append(pd.DataFrame(sim_table.T))
        scores_by_flag = {flag: [] for flag in ("calibration", "validation")}
        for run in range(n_runs):
            run_scores = {}
            for flag in ("calibration", "validation"):
                mask = _observed_period_mask(observed, flag).to_numpy()
                obs = pd.to_numeric(observed.iloc[:, 1], errors="coerce").to_numpy()[mask]
                sim = sim_table[run, mask]
                score = calculate_objective(obs, sim, objective.lower()) if mask.any() else float("nan")
                run_scores[flag] = score; scores_by_flag[flag].append(score)
            obj_cali[run] += run_scores["calibration"] if np.isfinite(run_scores["calibration"]) else 0
            obj_valid[run] += run_scores["validation"] if np.isfinite(run_scores["validation"]) else 0
        per_cali.append(scores_by_flag["calibration"]); per_valid.append(scores_by_flag["validation"])
    nvars = max(1, len(observed_data))
    return {"objective_calibration": obj_cali / nvars, "objective_validation": obj_valid / nvars,
            "simulation_data": all_sim, "per_criteria_calibration": per_cali,
            "per_criteria_validation": per_valid, "error": False}


def missing_swat_run_inputs(settings: dict, required: Sequence[str] | None = None) -> list[str]:
    """List required classic-SWAT run settings absent or explicitly None."""
    required = required or ("working_directory", "parameter_selection", "hru_info", "swat_parameters",
                            "txtinout_folder", "output_extraction", "n_workers", "swat_executable",
                            "simulation_time", "calibration_date_range")
    return [key for key in required if settings.get(key) is None]


def prepare_observed_data(files: Sequence[str | Path], expected_count: int | None = None,
                          validator=None) -> dict:
    """Read observed CSV files into stem-keyed tables of date, value and period.

    Extra source columns are ignored. Blank values and period labels are retained.
    Required header names match exactly, except for case.
    """
    ordered = sort_observed_data_file([str(p) for p in files])
    if expected_count is not None and len(ordered) != expected_count:
        return {"files": ordered, "data": {}, "message": f"Expected {expected_count} observed files"}
    frames: dict[str, pd.DataFrame] = {}
    message = ""
    for i, filename in enumerate(ordered, 1):
        expected = Path(filename).name
        match = re.fullmatch(r"obs_var_(\d+)\.csv", expected, re.IGNORECASE)
        named = re.fullmatch(r"[a-z0-9_]+_(?:\d+|outlet)\.csv", expected, re.IGNORECASE)
        if not named or (match and expected_count is not None and int(match.group(1)) != i):
            message = f"Expected column_name_location.csv; got {expected}"
            break
        source = pd.read_csv(filename, sep=None, engine="python", dtype=str,
                             keep_default_na=False)
        columns = {str(column).lower(): column for column in source.columns}
        date_column = columns.get("date")
        value_column = columns.get("value")
        period_column = columns.get("calibration_or_validation")
        if any(column is None for column in (date_column, value_column, period_column)):
            message = f"{expected} needs date, value and calibration_or_validation columns"
            break
        frame = source.loc[:, [date_column, value_column, period_column]].copy()
        frame.columns = ["date", "value", "calibration_or_validation"]
        frame["date"] = frame["date"].str.strip()
        valid_dates = frame["date"].str.fullmatch(r"\d{4}-\d{2}-\d{2}")
        if not valid_dates.all() or pd.to_datetime(frame["date"], format="%Y-%m-%d", errors="coerce").isna().any():
            message = f"{expected} has dates outside yyyy-mm-dd format"
            break
        values = frame["value"].str.strip()
        frame["value"] = pd.to_numeric(values.replace("", float("nan")), errors="coerce")
        if (values.ne("") & frame["value"].isna()).any():
            message = f"{expected} has non-numeric observed values"
            break
        periods = frame["calibration_or_validation"].str.strip().str.lower()
        if not periods.isin(("", "calibration", "validation")).all():
            message = f"{expected} has invalid calibration/validation labels"
            break
        frame["calibration_or_validation"] = periods
        message = validator(frame) if validator else ""
        if message:
            break
        frames[Path(expected).stem] = frame
    return {"files": ordered, "data": frames, "message": message}


def extract_example_data(source: str | Path, destination: str | Path,
                         *, overwrite: bool = False) -> Path:
    """Copy the supplied classic-SWAT TxtInOut example into a new directory."""
    source, destination = Path(source), Path(destination)
    if not source.is_dir():
        raise FileNotFoundError(source)
    if destination.exists():
        if not overwrite:
            raise FileExistsError(destination)
        shutil.rmtree(destination)
    shutil.copytree(source, destination)
    return destination


def sampling_approach_defaults(approach: str) -> str:
    """Return the concise default input associated with classic R-SWAT workflows."""
    defaults = {
        "Sensi_Cali_(uniform_Latin_Hypercube_Sampling)": "100",
        "Cali_(Dynamically_Dimensioned_Search)": "100, 1",
        "Cali_(Generalized_Likelihood_Uncertainty_Estimation)": "100",
    }
    try:
        return defaults[approach]
    except KeyError as error:
        raise ValueError(f"No classic-SWAT default for approach {approach!r}") from error


def update_single_file(destination: str | Path, filename: str, file_content: Sequence[str],
                       lines: Sequence[int], positions: Sequence[Sequence[int]],
                       methods: Sequence[str], values: Sequence[float],
                       precisions: Sequence[int], absolute_min: Sequence[float],
                       absolute_max: Sequence[float]) -> Path:
    """Apply indexed parameter edits to one copied SWAT file, including soil layers."""
    content = list(file_content)
    if not all(len(x) == len(lines) for x in (positions, methods, values, precisions, absolute_min, absolute_max)):
        raise ValueError("All parameter metadata arrays must match lines length")
    for i, line_no in enumerate(lines):
        li = int(line_no) - 1
        if not 0 <= li < len(content):
            raise IndexError(f"SWAT line number out of range: {line_no}")
        start, end = map(int, positions[i])
        # R metadata uses 1-based inclusive positions.
        start -= 1
        old_line = content[li]
        field_width = end - start
        spans = [(start, end)]
        if filename.lower().endswith(".sol") and int(line_no) >= 8:
            # SWAT soil property rows repeat fixed-width values for each layer.
            suffix = old_line[start:]
            spans = [(start + match.start(), start + match.end())
                     for match in re.finditer(r"\S+", suffix)]
        for left, right in spans:
            try:
                current = float(content[li][left:right])
            except ValueError as error:
                raise ValueError(f"Cannot parse value in {filename}:{line_no}") from error
            method = methods[i].strip().lower()
            new = float(values[i]) if method == "replace" else current * (1 + float(values[i])) if method == "relative" else current + float(values[i])
            new = min(float(absolute_max[i]), max(float(absolute_min[i]), new))
            rendered = f"{new:.{int(precisions[i])}f}"
            width = right - left if len(spans) > 1 else field_width
            if len(rendered) > width:
                raise ValueError(f"Updated value does not fit {filename}:{line_no}")
            content[li] = content[li][:left] + rendered.rjust(width) + content[li][right:]
    dest = Path(destination) / filename
    dest.write_text("\n".join(content) + "\n", encoding="cp1252", newline="")
    return dest


def update_multi_file(destination: str | Path, filenames: Sequence[str],
                      contents: Sequence[Sequence[str]], line_locations,
                      positions, methods, apply_values, precisions, minima, maxima) -> list[Path]:
    """Apply each file's parameter edits and return the written file paths."""
    if len(filenames) != len(contents):
        raise ValueError("filenames and contents must have equal lengths")
    results = []
    for i, (filename, content) in enumerate(zip(filenames, contents)):
        results.append(update_single_file(
            destination, filename, content, line_locations[i], positions[i], methods[i],
            apply_values[i], precisions[i], minima[i], maxima[i]))
    return results


def build_parameter_update_plan(hru_info: pd.DataFrame, selection: pd.DataFrame,
                                swat_parameters: pd.DataFrame,
                                txtinout_folder: str | Path) -> dict:
    """Resolve selected classic-SWAT parameters to target files and fixed columns.

    Parameter selection columns follow R-SWAT order: parameter, change method,
    min, max, then optional subbasin/land-use/soil/slope criteria.
    """
    root = Path(txtinout_folder)
    metadata = swat_parameters.set_index("parameter")
    plan: dict[str, list[dict]] = {}
    for row in selection.itertuples(index=False, name=None):
        name, method = str(row[0]).strip(), str(row[1]).strip()
        if name not in metadata.index:
            raise KeyError(f"Parameter absent from SWAT metadata: {name}")
        meta = metadata.loc[name]
        extension = name.rsplit(".", 1)[-1]
        if len(row) >= 8 and extension in {"hru", "gw", "mgt", "chm", "sdr", "sep", "sol"}:
            criteria = {key: str(row[idx]).split(",") for key, idx in (("sub", 4), ("lu", 5), ("soil", 6), ("slope", 7))}
            selected = hru_subset(hru_info, criteria)
            files = [Path(file).with_suffix("." + extension).name for file in selected]
        elif extension in {"sub", "rte", "swq", "pnd"}:
            subs = hru_info["subbasin_number"].unique().tolist() if len(row) < 5 or str(row[4]).strip().lower() == "all" else [int(v) for v in str(row[4]).split(",")]
            files = [f"{int(sub):05d}0000.{extension}" for sub in subs]
        elif extension in {"bsn", "wwq"}:
            files = [f"basins.{extension}"]
        else:
            files = sorted(path.name for path in root.glob(f"*.{extension}"))
        for filename in files:
            plan.setdefault(filename, []).append({
                "parameter": name, "line": int(meta.line_number),
                "positions": (int(meta.start_position), int(meta.end_position)),
                "method": method, "minimum": float(meta.absolute_min),
                "maximum": float(meta.absolute_max), "precision": int(meta.precision),
            })
    for filename in plan:
        if not (root / filename).is_file():
            raise FileNotFoundError(root / filename)
    return {"files": list(plan), "updates": plan,
            "contents": {name: (root / name).read_text(encoding="cp1252", errors="replace").splitlines()
                         for name in plan}}


def dds_candidate(parameter_bounds, current_values, iteration: int, total_iterations: int,
                  perturbation_rate: float = 0.2, *, seed: int | None = None) -> np.ndarray:
    """Generate a DDS candidate with reflection at parameter bounds."""
    bounds = np.asarray(parameter_bounds, dtype=float)
    current = np.asarray(current_values, dtype=float)
    if bounds.shape != (len(current), 2) or not 1 <= iteration <= total_iterations:
        raise ValueError("bounds must be n_parameters x 2 and iteration within run")
    if not 0 <= perturbation_rate <= 1:
        raise ValueError("perturbation_rate must be in [0, 1]")
    rng = np.random.default_rng(seed)
    probability = 1 - np.log(iteration) / np.log(total_iterations) if total_iterations > 1 else 1
    selected = np.flatnonzero(rng.random(len(current)) < probability)
    if not len(selected):
        selected = np.array([rng.integers(len(current))])
    result = current.copy()
    result[selected] += perturbation_rate * (bounds[selected, 1] - bounds[selected, 0]) * rng.normal(size=len(selected))
    for i in selected:
        lo, hi = bounds[i]
        while result[i] < lo or result[i] > hi:
            result[i] = 2 * lo - result[i] if result[i] < lo else 2 * hi - result[i]
        result[i] = np.clip(result[i], lo, hi)
    return result


def output_extraction_table(data: Sequence[dict], columns: Sequence[str]) -> pd.DataFrame:
    """Create a validated editable-dataframe model for output extraction rows."""
    frame = pd.DataFrame(data, columns=columns)
    if frame.columns.duplicated().any():
        raise ValueError("column names must be unique")
    return frame


__all__ = ["get_hru_info", "get_info_hru_header", "hru_subset", "get_rch_number",
           "read_file_content", "read_file_cio", "prepare_swat_parameter_value", "get_param_range",
           "load_swat_param", "get_sim_time", "copy_all_except", "split_parameter_sets",
           "validate_behavioral_threshold", "glue", "pr_factor", "read_all_out_var",
           "lhs_range", "per_criteria", "update_swat_parameter_file",
           "sort_observed_data_file", "behavioral_simulations", "prepare_worker_folders",
           "run_swat_workers", "get_parameter_values", "observed_to_list", "sim_to_list",
           "yearly_output_locations", "get_number_output_var", "read_swat_table",
           "read_watout_file", "read_output_file", "save_simulation_outputs",
           "behavioral_indices", "update_single_file", "update_multi_file",
           "behavioral_uncertainty", "calibration_objectives",
           "missing_swat_run_inputs", "prepare_observed_data",
           "extract_example_data", "sampling_approach_defaults",
           "build_parameter_update_plan",
           "dds_candidate", "output_extraction_table"]
