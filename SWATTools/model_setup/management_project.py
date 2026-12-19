"""Resolve HRUs from the active subbasin links and edit only requested inputs."""
from __future__ import annotations

import csv
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
import re

from .management import (
    INTEGERS, Assignment, ManagementPlan, edit_records, merge_edits, numeric, parse_schedule, practice_lines, rotation_lines,
)
from .management_catalog import DATABASE, DRAINS, HEADER, HRU_FIELDS
from .qswat_database import indexed_rows, load_reference, range_defaults
from .reservoir_scenario import Project, _input_file
from .swat2012_writer import management_lines, render, swat_name
from .water_project import water_updates


@dataclass(frozen=True)
class HRU:
    name: str
    subbasin: int
    land: str
    subfile: Path | None = None
    line: int = 0
    ops: Path | None = None
    hru: Path | None = None
    drain: Path | None = None

    @property
    def label(self) -> str:
        return f"{self.name} · {self.land} · Subbasin {self.subbasin}"


def setup_templates(gis: Path, database: Path):
    """Match write_txtinout's within-subbasin numbering and SQLite defaults."""
    counts = Counter()
    hrus, soils = {}, {}
    with (gis / "hrus.csv").open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            sub = int(row["Subbasin"])
            counts[sub] += 1
            name = swat_name(sub, counts[sub]) + ".mgt"
            hrus[name] = HRU(name, sub, row["LUSE_CODE"])
            soils[name] = row["SOIL_NAME"]
    data = load_reference(database, set(soils.values()))
    by_soil = indexed_rows(data["usersoil"], "SNAM")
    crops, urban = indexed_rows(data["crop"], "CPNM"), indexed_rows(data["urban"], "URBNAME")
    tables = {}
    for table, source, key, label in (
        ("plant", "crop", "ICNUM", "CPNM"), ("urban", "urban", "IUNUM", "URBNAME"),
        ("fert", "fert", "IFNUM", "FERTNM"), ("pest", "pest", "IPNUM", "PNAME"),
        ("till", "till", "ITNUM", "TILLNM"),
    ):
        tables[table] = {int(r[key]): str(r[label]).strip() for r in data[source]}

    drains = _basin_drains(render("bsn", range_defaults(data["bsnrng"])))

    def template(name: str) -> tuple[list[str], list[str], dict]:
        code = hrus[name].land
        land = crops.get(code) or urban.get(code)
        if not land or soils[name] not in by_soil:
            raise ValueError(f"Unknown land use or soil for {name} in the reference database.")
        schedule = str(land.get("OpSchedule") or code)
        rows = [r for r in data["OpSchedules"] if str(r["LANDUSE"]).strip() == schedule] if code in crops else []
        hru = render("hru", range_defaults(data["hrurng"]), {"OV_N": land["OV_N"]})
        return (management_lines(land, by_soil[soils[name]], rows, name, code not in crops),
                [], {**_values(hru, HRU_FIELDS), **drains})

    return hrus, tables, template


def project_hrus(project: Project) -> dict[str, HRU]:
    hrus = {}
    seen = set()
    for cmd in project.commands:
        if cmd.code != 1:
            continue
        sub = _input_file(project.folder, project.lines[cmd.line+1][10:23], ".sub")
        lines = sub.read_bytes().splitlines()
        if len(lines) < 61 or not lines[52].split():
            raise ValueError(f"Incomplete HRU table in {sub.name}.")
        count = int(lines[52].split()[0])
        if count < 0 or len(lines) < 61 + count:
            raise ValueError(f"Invalid HRU count in {sub.name}.")
        for i in range(61, 61 + count):
            path = _input_file(project.folder, lines[i][13:26], ".mgt")
            if path.name.casefold() in seen:
                raise ValueError(f"Shared management file {path.name}. Assign unique HRU files before editing.")
            seen.add(path.name.casefold())
            ops = lines[i][65:78].strip()
            with path.open("rb") as handle:
                match = re.search(rb"\bLuse:\s*(\S+)", handle.readline(), re.I)
            land = match[1].decode("latin1") if match else "Unknown"
            drain = lines[i][91:104].strip()
            hrus[path.name] = HRU(path.name, cmd.number, land, sub, i,
                                  _input_file(project.folder, ops, ".ops") if ops else None,
                                  _input_file(project.folder, lines[i][:13], ".hru"),
                                  _input_file(project.folder, drain, ".sdr") if drain else None)
    if not hrus:
        raise ValueError("No management records found in the routed subbasins.")
    return hrus


def project_tables(folder: Path) -> dict[str, dict[int, str]]:
    """Use the project's own IDs, including locally added crops and products."""
    cio = _input_file(folder, b"file.cio", ".cio").read_bytes().splitlines()
    if len(cio) < 53:
        raise ValueError("Incomplete database list in file.cio.")
    tables = {}
    for i, (table, stride, width, end) in enumerate((
        ("plant", 5, 4, 10), ("till", 1, 4, 15), ("pest", 1, 3, 20),
        ("fert", 1, 4, 13), ("urban", 2, 3, 8),
    ), 48):
        path = _input_file(folder, cio[i][:13], "")
        lines = path.read_text(encoding="latin1").splitlines()
        tables[table] = {int(row[:width]): row[width:end].strip() for row in lines[::stride]
                         if row[:width].strip().isdigit() and int(row[:width]) > 0}
    return tables


def _values(lines: list[str], fields: dict) -> dict:
    return {key: float(lines[n-1].split("|")[0].strip()) for n, key in fields.items()
            if len(lines) >= n and lines[n-1].split("|")[0].strip()}


def _basin_drains(lines: list[str]) -> dict:
    fields = dict(zip((118, 119, 120, 121, 122, 129), DRAINS.values()))
    values = _values(lines, fields)
    if not values.get("DRAIN_CO"):
        values["DRAIN_CO"] = 10
    if not values.get("SSTMAXD"):
        values["SSTMAXD"] = 20
    return values


def companion_settings(hru: HRU) -> dict:
    values = _values(hru.hru.read_text(encoding="latin1").splitlines(), HRU_FIELDS)
    if hru.drain:
        drains = _values(hru.drain.read_text(encoding="latin1").splitlines(), DRAINS)
    else:
        folder = hru.subfile.parent
        cio = _input_file(folder, b"file.cio", ".cio").read_bytes().splitlines()
        bsn = _input_file(folder, cio[46][:13], ".bsn")
        drains = _basin_drains(bsn.read_text(encoding="latin1").splitlines())
    return {**values, **drains}


def read_settings(lines: list[str]) -> dict:
    if len(lines) < 30:
        raise ValueError("Expected 30 management header lines.")
    settings = {}
    for n, key in HEADER.items():
        field = lines[n-1].partition("|")[0].strip()
        if not field:
            raise ValueError(f"Missing {key} at management line {n}.")
        settings[key] = (int if key in INTEGERS else float)(field.split()[0])
    return settings


def check_ids(record: dict, tables: dict, *, initial: bool = False) -> None:
    for key in DATABASE.keys() & record.keys():
        value = numeric(key, record[key])
        if initial and not value:
            continue
        if value not in tables[DATABASE[key]]:
            raise ValueError(f"Unknown {key} = {value} in the project database.")


def _check_sources(event: dict, settings: dict, project: Project, basins: set[int], hru_id: int) -> None:
    automatic = event.get("MGT_OP") == 10
    kind = event.get("IRR_SCA" if automatic else "IRR_SC") or settings["IRRSC"]
    # readmgt substitutes the watershed HRU index, not its subbasin, for a zero IRRNO.
    number = event.get("IRR_NOA" if automatic else "IRR_NO") or settings["IRRNO"] or hru_id
    ids = {1: project.reaches, 2: project.reservoirs, 3: basins, 4: basins}
    if kind in ids and number not in ids[kind]:
        raise ValueError(f"No irrigation location {number} for source type {kind}. Set an explicit source ID.")


def _change_number(line: bytes, value: float | int) -> bytes:
    match = re.match(rb"\s*[^|\s]+", line)
    if not match:
        raise ValueError("Missing header value.")
    if float(match[0]) == value:
        return line
    return str(value).encode("ascii").rjust(match.end()) + line[match.end():]


def _link_file(lines: list[bytes], hru: HRU, filename: bytes, start: int = 65) -> None:
    # readsub.f90 format 5300: leave the aquifer, septic, drain and landscape fields intact.
    old = lines[hru.line]
    row = old.rstrip(b"\r\n")
    lines[hru.line] = row[:start].ljust(start) + filename.ljust(13) + row[start+13:] + old[len(row):]


def _new_companion(preferred: Path, occupied: set[str]) -> Path:
    """Never overwrite a detached input, including a previous .ops schedule."""
    candidate = preferred
    i = 0
    while candidate.name.casefold() in occupied:
        i += 1
        candidate = preferred.with_name(f"m{i:08d}{preferred.suffix}")
    occupied.add(candidate.name.casefold())
    return candidate


def _edit_companions(hru: HRU, changes: dict, subs: dict, links: Counter,
                     occupied: set, newline: bytes, updates: dict) -> None:
    for fields, path in ((HRU_FIELDS, hru.hru), (DRAINS, hru.drain)):
        if not changes.keys() & set(fields.values()):
            continue
        if not path:
            path = _new_companion(hru.subfile.parent / Path(hru.name).with_suffix(".sdr"), occupied)
            values = {**companion_settings(hru), **changes}
            if missing := set(DRAINS.values()) - values.keys():
                raise ValueError(f"Supply missing basin drain defaults: {sorted(missing)}")
            lines = [b"SWAT2012 tile drainage" + newline]
            lines.extend(f"{numeric(k, values[k])} | {k}".encode("ascii") + newline for k in DRAINS.values())
            if hru.subfile not in subs:
                subs[hru.subfile] = hru.subfile.read_bytes().splitlines(keepends=True)
            _link_file(subs[hru.subfile], hru, path.name.encode("cp1252"), 91)
        else:
            if links[path.name.casefold()] > 1:
                raise ValueError(f"Cannot change shared companion file {path.name}.")
            lines = path.read_bytes().splitlines(keepends=True)
            for n, key in fields.items():
                if key in changes:
                    if n > len(lines):
                        raise ValueError(f"Missing field {key} in {path.name}.")
                    lines[n-1] = _change_number(lines[n-1], numeric(key, changes[key]))
        updates[path] = b"".join(lines)


@dataclass(frozen=True)
class InputEdit:
    path: Path
    before: bytes | None
    after: bytes


def _schedule(hru: HRU, dated: bool) -> list:
    path = hru.ops if dated else hru.subfile.parent / hru.name
    if not path:
        return []
    return parse_schedule(path.read_text(encoding="latin1").splitlines()[1 if dated else 30:], dated)


def plan_edits(project: Project, plans: tuple[Assignment, ...]) -> list[InputEdit]:
    """Validate all assignments and preview exact file changes without writing."""
    water = tuple(p for p in plans if not isinstance(p, ManagementPlan))
    plans = tuple(p for p in plans if isinstance(p, ManagementPlan))
    updates = water_updates(project, water) if water else {}
    hrus = project_hrus(project) if plans else {}
    tables = project_tables(project.folder) if plans else {}
    basins = {h.subbasin for h in hrus.values()}
    hru_ids = {name: i for i, name in enumerate(hrus, 1)}
    links = Counter(p.name.casefold() for h in hrus.values() for p in (h.ops, h.hru, h.drain) if p)
    occupied = {p.name.casefold() for p in project.folder.iterdir()}
    subs = {}
    modified = set()
    for plan in plans:
        if set(plan.targets) - hrus.keys():
            raise ValueError("An assigned HRU is no longer in this project.")
        source = hrus.get(plan.edit_template)
        base_rotation = _schedule(source, False) if source and plan.rotation is not None else None
        base_practices = _schedule(source, True) if source and plan.practices is not None else None
        check_ids(plan.settings, tables, initial=True)
        for year in plan.rotation or []:
            for event in year:
                check_ids(event, tables)
        for event in plan.practices or []:
            check_ids(event, tables)
            if int(event["YEAR"]) < project.year:
                raise ValueError(f"Practices must not precede the simulation start year {project.year}.")
        for target in plan.targets:
            if target not in hrus or target in modified:
                raise ValueError(f"Unknown or repeated HRU: {target}.")
            modified.add(target)
            hru = hrus[target]
            path = project.folder / target
            original = path.read_bytes()
            lines = original.splitlines(keepends=True)
            settings = read_settings([line.decode("latin1") for line in lines[:30]])
            for n, key in HEADER.items():
                if key in plan.settings:
                    settings[key] = numeric(key, plan.settings[key])
                    lines[n-1] = _change_number(lines[n-1], settings[key])
            if ({"IGRO", "PLANT_ID"} & plan.settings.keys()) and settings["IGRO"] and not settings["PLANT_ID"]:
                raise ValueError(f"{target}: select a plant for the initial growing season.")
            if {"IRRSC", "IRRNO"} & plan.settings.keys():
                _check_sources({}, settings, project, basins, hru_ids[target])
            newline = b"\r\n" if b"\r\n" in original else b"\n"
            rotation, practices = plan.rotation, plan.practices
            if source and source != hru:
                if rotation is not None:
                    rotation = merge_edits(base_rotation, rotation, _schedule(hru, False), False)
                if practices is not None:
                    practices = merge_edits(base_practices, practices, _schedule(hru, True), True)
            if rotation is not None:
                rotation_lines(rotation)
                for year in rotation:
                    for event in year:
                        if event["MGT_OP"] in (2, 10):
                            _check_sources(event, settings, project, basins, hru_ids[target])
                if len(_schedule(hru, False)) != len(rotation):
                    lines[28] = _change_number(lines[28], len(rotation))
                lines[30:] = edit_records(lines[30:], rotation, False, newline)

            _edit_companions(hru, plan.settings, subs, links, occupied, newline, updates)
            count = 0
            if practices is not None:
                practice_lines(practices)
                count = len(practices)
                if hru.subfile not in subs:
                    subs[hru.subfile] = hru.subfile.read_bytes().splitlines(keepends=True)
                if count:
                    ops = hru.ops
                    raw = ops.read_bytes().splitlines(keepends=True) if ops else []
                    if not ops or links[ops.name.casefold()] > 1:
                        ops = _new_companion(path.with_suffix(".ops"), occupied)
                        _link_file(subs[hru.subfile], hru, ops.name.encode("cp1252"))
                    title = raw[0] if raw else f"SWAT2012 dated practices for {target}".encode("cp1252")
                    sep = b"\r\n" if title.endswith(b"\r\n") else b"\n" if raw else newline
                    records = edit_records(raw[1:], practices, True, sep)
                    updates[ops] = title.rstrip(b"\r\n") + sep + b"".join(records)
                elif hru.ops:
                    _link_file(subs[hru.subfile], hru, b"")  # retain unlinked inputs
            elif hru.ops and rotation is not None:
                count = len(_schedule(hru, True))

            # hruallo counts physical .mgt records + 1 for both schedules.
            # schedule_ops reads one past the last practice. Blank records
            # after the final 17 are ignored by readmgt but reserve capacity.
            if count > len(lines) - 30:
                if not lines[-1].endswith(b"\n"):
                    lines[-1] += newline
                lines.extend([newline] * (count - (len(lines) - 30)))
            updates[path] = b"".join(lines)
    updates.update({sub: b"".join(lines) for sub, lines in subs.items()})
    edits = []
    for path, data in updates.items():
        old = path.read_bytes() if path.exists() else None
        if data != old:
            edits.append(InputEdit(path, old, data))
    return edits


def apply_management(project: Project, plans: tuple[Assignment, ...]) -> None:
    """Apply validated edits inside a staging directory only."""
    for edit in plan_edits(project, plans):
        edit.path.write_bytes(edit.after)
