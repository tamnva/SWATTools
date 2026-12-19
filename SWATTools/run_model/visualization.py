"""Join printed SWAT measurements to Model setup feature identifiers."""
from __future__ import annotations

from pathlib import Path
import re

import numpy as np
import pandas as pd

from .output_catalogue import output_columns, print_frequency
from .rswat_compat import get_sim_time, read_swat_table


def _overlay_id(folder: Path, gis: int) -> int:
    # SWAT numbers modeled HRUs consecutively, even after filtering the overlay.
    path = folder / f"{gis:09d}.hru"
    with path.open(encoding="cp1252") as stream:
        match = re.search(r"Watershed HRU:\s*(\d+)", stream.readline())
    if not match:
        raise ValueError(f"No watershed HRU identifier in {path.name}")
    return int(match[1])


def measurement_grid(path: Path, variable: str) -> pd.DataFrame:
    """Return one row per reporting date and one column per mapped feature."""
    timing = get_sim_time(path.parent)
    step = print_frequency(path)
    if step is None:
        step = timing["time_step_code"]
    if step not in (0, 1, 2):
        raise ValueError(f"Unsupported reporting interval: {step}")
    frame = read_swat_table(path, time_step=step)
    names = output_columns(path)
    if frame.empty or frame.shape[1] != len(names) or names.count(variable) != 1:
        raise ValueError(f"Check {path.name} against the print settings in file.cio.")
    frame.columns = names
    ids = frame.iloc[:, 1].astype(int)
    if path.name == "output.hru":
        gis = frame["gis"].astype(int)
        ids = gis.map({key: _overlay_id(path.parent, key) for key in gis.unique()})
    count = ids.nunique()
    # Allow output with or without the warm-up interval, but never invent dates
    # for incomplete time blocks or include annual summaries in monthly plots.
    for field in ("start_eval", "start_sim"):
        start = pd.Timestamp(timing[field])
        if step != 1:
            start = start.replace(day=1, month=start.month if step == 0 else 1)
        dates = pd.date_range(start, timing["end_sim"], freq=("MS", "D", "YS")[step])
        if len(dates) * count == len(frame):
            break
    else:
        raise ValueError(f"Incomplete reporting periods in {path.name}. Check the run dates.")
    index = dates.repeat(count)
    if "mon" in frame:
        periods = (index.month, index.dayofyear, index.year)[step]
        valid = np.array_equal(frame["mon"].astype(int), periods)
    else:
        valid = np.array_equal(pd.to_datetime(frame[["year", "month", "day"]]), index)
    if not valid:
        raise ValueError(f"Reporting dates in {path.name} do not match file.cio.")
    values = pd.to_numeric(frame[variable], errors="coerce").replace([np.inf, -np.inf], np.nan)
    grid = pd.DataFrame({"date": index, "feature": ids, "value": values})
    return grid.pivot(index="date", columns="feature", values="value").dropna(axis=1, how="all")
