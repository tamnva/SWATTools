"""Ordered SWAT layouts from the Fortran writers and SWAT I/O chapters 3 and 33."""

from __future__ import annotations

import csv
import re
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import pandas as pd

from .get_hru_info import get_hru_info

SELECTION_COLUMNS = ["output_file", "column_name", "location"]


def normalize_outputs(table: pd.DataFrame) -> pd.DataFrame:
    """Accept legacy R-SWAT selections at input boundaries only."""
    if set(table.columns) == {"FileType", "FileName", "Column", "Reach"}:
        if not table["FileType"].eq(table["FileName"]).all():
            raise ValueError("FileType and FileName must match for named SWAT outputs")
        table = table.drop(columns="FileType").rename(columns={
            "FileName": "output_file", "Column": "column_name", "Reach": "location"})
    if set(table.columns) != set(SELECTION_COLUMNS) or len(table.columns) != 3:
        raise ValueError("Expected output_file, column_name, location")
    table = table[SELECTION_COLUMNS].fillna("")
    table["location"] = table["location"].map(
        lambda value: ",".join(map(str, value)) if isinstance(value, list) else value
    )
    table = table.astype(str)
    return table.loc[~table.eq("").all(axis=1)].reset_index(drop=True)


RESERVOIR_FILES = ("output.rsv", "output2.rsv")
LOCATIONS = {"output.rch": "reach", "output.sub": "subbasin", "output.hru": "hru",
             **{file: "reservoir" for file in RESERVOIR_FILES}}
CATALOGUE = Path(__file__).resolve().parents[1] / "data" / "default_data" / "default_swat_outputs.csv"


@dataclass(frozen=True)
class Variable:
    name: str
    description: str
    unit: str

    @property
    def label(self) -> str:
        suffix = f" ({self.unit})" if self.unit else ""
        return f"{self.name} · {self.description}{suffix}"


@lru_cache(maxsize=1)
def _layout() -> dict[tuple[str, str], Variable]:
    """Preserve the Fortran writer order, including unlabelled metadata fields."""
    with CATALOGUE.open(encoding="utf-8", newline="") as stream:
        layout = {(r["output_file"], r["column_name"]): Variable(
            r["column_name"], r["description"], r["unit"]) for r in csv.DictReader(stream)}
    layout.update({("output2.rsv", name): v for (file, name), v in layout.items() if file == "output.rsv"})
    return layout


def _parts(filename: str) -> tuple[list[str], list[str]]:
    names = [name for file, name in _layout() if file == filename]
    last = "step" if filename == "watout.dat" else "area_km2"
    if filename in RESERVOIR_FILES:
        last = "mon"
    split = names.index(last) + 1
    return names[:split], names[split:]


@lru_cache(maxsize=1)
def output_catalogue() -> dict[tuple[str, str], Variable]:
    """Offer measurements and the previously selectable HRU GIS identifier."""
    return {(file, name): _layout()[file, name] for file in (*LOCATIONS, "watout.dat")
            for name in _parts(file)[1] + (["gis"] if file == "output.hru" else [])}


def print_frequency(path: Path) -> int | None:
    """Find the effective reporting frequency for standalone file reads."""
    cio = path.with_name("file.cio")
    if not cio.is_file():
        return None
    step = None
    for line in cio.read_text(encoding="cp1252").splitlines():
        value, _, comment = line.partition("|")
        key = comment.partition(":")[0].strip().lower()
        if key == "iprint":
            step = int(value.strip())
        elif key == "icalen" and int(value.strip()) == 1:
            return 1  # readfile.f90 forces daily printing for calendar dates.
    return step


def project_mode(folder: Path) -> int:
    """ISPROJ selects the reservoir writer and optional year suffix."""
    cio = folder / "file.cio"
    if not cio.is_file():
        return 0
    lines = cio.read_text(encoding="cp1252").splitlines()
    for line in lines:
        value, _, comment = line.partition("|")
        if comment.partition(":")[0].strip().lower() == "isproj":
            return int(value.strip())
    return int(lines[54].partition("|")[0].strip() or 0) if len(lines) >= 55 else 0


def reservoir_file(folder: Path) -> str:
    """The primary file has only headings for special project runs."""
    return "output2.rsv" if project_mode(folder) == 1 else "output.rsv"


def output_columns(path: Path) -> list[str]:
    """Use table order and readfile.f90 print switches, never output headings."""
    filename = path.name.lower()
    prefix, fields = _parts(filename)
    if filename in RESERVOIR_FILES:
        # routres prints a Julian day even with ICALEN, and always adds the year.
        if print_frequency(path) == 1 or project_mode(path.parent) == 2:
            fields.append("project_year")
        return prefix + fields
    cio = path.with_name("file.cio")
    if filename == "watout.dat" or not cio.is_file():
        return prefix + fields
    lines = cio.read_text(encoding="cp1252").splitlines()
    settings = {}
    marker = f"{LOCATIONS[filename]} output variables:"
    for i, line in enumerate(lines):
        value, _, comment = line.partition("|")
        key = comment.partition(":")[0].strip().lower()
        if key in {"icalen", "isproj"}:
            settings[key] = int(value.strip())
        if line.strip().lower() == marker:
            if i + 1 == len(lines):
                raise ValueError(f"Missing {filename} print selection in {cio}")
            limit = 15 if filename == "output.sub" else 20
            slots = lines[i + 1].partition("|")[0].replace(",", " ").split()[:limit]
            ids = [int(token) for token in slots]
            if ids and ids[0] > 0:
                # The writer uses the first N slots, N = count of positive IDs.
                selected = ids[:sum(v > 0 for v in ids)]
                if any(not 1 <= v <= len(fields) for v in selected):
                    raise ValueError(f"Invalid {filename} print selection in {cio}")
                fields = [fields[v - 1] for v in selected]
    if settings.get("icalen") == 1:
        i = prefix.index("mon")
        prefix[i:i + 1] = ["month", "day", "year"]
    if settings.get("isproj") == 2 and filename != "output.sub":
        fields.append("project_year")
    return prefix + fields


def _routing_lines(folder: Path) -> list[str]:
    cio = folder / "file.cio"
    if not cio.is_file():
        return []
    lines = cio.read_text(encoding="cp1252").splitlines()
    if len(lines) < 7:
        return []
    routing = folder / lines[6].partition("|")[0].strip()
    return routing.read_text(encoding="cp1252").splitlines() if routing.is_file() else []


def location_ids(filename: str, folder: Path) -> set[int]:
    """Return selectable model IDs, without relying on previous simulation results."""
    if filename in RESERVOIR_FILES:
        from SWATTools.model_setup.reservoir_scenario import read_project

        if filename != reservoir_file(folder) or not (folder / "file.cio").is_file():
            return set()
        return set(read_project(folder).reservoirs)
    if filename == "output.hru":
        return set(get_hru_info(folder)["hru_number"].astype(int))
    suffix = ".rte" if filename == "output.rch" else ".sub"
    ids = {int(p.stem[:-4]) for p in folder.glob(f"*{suffix}")
           if p.is_file() and p.stem.isdigit() and len(p.stem) > 4 and p.stem.endswith("0000")}
    # Ignore leftover files for locations removed from the routing network.
    command = "route" if filename == "output.rch" else "subbasin"
    active = {int(parts[3]) for line in _routing_lines(folder)
              if len(parts := line.split()) >= 4 and parts[0].lower() == command and parts[3].isdigit()}
    return ids & active if active else ids


def series_stem(column: str, location: int | float | None, filename: str = "") -> str:
    """Shared basename for observations and per-worker output files."""
    suffix = "outlet" if location is None else str(int(location))
    prefix = "rsv_" if filename in RESERVOIR_FILES else ""
    return f"{prefix}{column.lower()}_{suffix}"


def validate_outputs(table: pd.DataFrame, model: str | Path) -> pd.DataFrame:
    """Validate all extraction rows against the selected model before launching SWAT."""
    table = normalize_outputs(table)
    if table.empty:
        raise ValueError("output_extraction needs at least one row")
    folder = Path(model).expanduser()
    if not (folder / "file.cio").is_file():
        raise FileNotFoundError(f"Missing file.cio in {folder}")
    layouts: dict[str, list[str]] = {}
    locations: dict[str, set[int]] = {}
    seen: dict[str, int] = {}

    def check_stem(filename: str, column: str, location: int | None, row: int) -> None:
        stem = series_stem(column, location, filename)
        if stem in seen:
            raise ValueError(f"output_extraction row {row}: duplicate filename {stem}_worker_1.csv "
                             f"also requested by row {seen[stem]}. Choose distinct variables or locations.")
        seen[stem] = row

    for index, (file, names, ids) in enumerate(table.itertuples(index=False, name=None), 1):
        context = f"output_extraction row {index} ({file})"
        if file not in LOCATIONS and file != "watout.dat":
            raise ValueError(f"{context}: unknown output_file. Choose {', '.join(LOCATIONS)} or watout.dat.")
        if file not in layouts:
            if file in RESERVOIR_FILES and file != reservoir_file(folder):
                raise ValueError(f"{context}: ISPROJ requires {reservoir_file(folder)}.")
            layouts[file] = output_columns(folder / file)
        layout = layouts[file]
        columns = [name.strip().lower() for name in names.split(",")]
        for name in columns:
            if name.isdecimal():
                if not 1 <= int(name) <= len(layout):
                    raise ValueError(f"{context}: column_name position {name} is outside 1–{len(layout)}.")
            elif layout.count(name) != 1:
                reason = "not printed exactly once by file.cio" if (file, name) in _layout() else "unknown"
                raise ValueError(f"{context}: column_name {name!r} is {reason}.")
        if file == "watout.dat":
            if ids.strip():
                raise ValueError(f"{context}: leave location empty for the outlet.")
            routing = _routing_lines(folder)
            if routing and not any(line.strip().lower() == file for line in routing):
                raise ValueError(f"{context}: output_file is not enabled in the routing file.")
            for name in columns:
                check_stem(file, name, None, index)
            continue
        groups = ids.split("*")
        if len(groups) != len(columns):
            raise ValueError(f"{context}: provide one location group per column_name, separated by *.")
        if file not in locations:
            locations[file] = location_ids(file, folder)
        for name, group in zip(columns, groups, strict=True):
            for token in group.split(","):
                token = token.strip()
                match = re.fullmatch(r"([0-9]+)(?:\.0+)?", token)
                if not match or int(match[1]) < 1:
                    raise ValueError(f"{context}: location {token!r} must be a positive integer.")
                if int(match[1]) not in locations[file]:
                    raise ValueError(f"{context}: unknown location {token!r}; "
                                     f"no such {LOCATIONS[file]} in {folder}.")
                check_stem(file, name, int(match[1]), index)
    return table


def variable_name(filename: str, name: str) -> str:
    """Describe named selections without changing legacy positional inputs."""
    item = output_catalogue().get((filename, str(name).strip().lower()))
    return item.label if item else str(name)
