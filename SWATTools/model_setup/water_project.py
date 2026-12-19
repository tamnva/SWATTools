"""Resolve water uses and routing edits against the active SWAT2012 network."""
from __future__ import annotations

from collections import defaultdict
from datetime import date, timedelta
from pathlib import Path
import re

from .reservoir_scenario import Project, _commands, _input_file, _replace_field
from .swat2012_writer import fig_command
from .water_management import FREQUENCIES, USES, PointSource, Transfer, WaterUse, point_records, real_field


def simulation_period(project: Project) -> tuple[date, date, int]:
    lines = _input_file(project.folder, b"file.cio", ".cio").read_bytes().splitlines()
    years, first, last, step = (int(lines[i].split()[0]) for i in (7, 9, 10, 14))
    start = date(project.year, 1, 1) + timedelta(days=max(first, 1)-1)
    end = date(project.year + years - 1, 1, 1) + timedelta(days=last-1) if last else date(project.year + years - 1, 12, 31)
    return start, end, step


def _water_path(project: Project, variable: str, site: int) -> Path:
    if variable == "WURESN":
        if site not in project.files:
            raise ValueError(f"No reservoir {site}.")
        return project.files[site]
    files = {}
    for c in project.commands:
        if c.code == 1:
            sub = _input_file(project.folder, project.lines[c.line+1][10:23], ".sub")
            lines = sub.read_bytes().splitlines()
            if len(lines) < 33:
                raise ValueError(f"Missing WUSFILE in {sub.name}.")
            files[c.number] = _input_file(project.folder, lines[32][:13], ".wus")
    if site not in files or list(files.values()).count(files[site]) != 1:
        raise ValueError("Select a subbasin with a unique water-use file.")
    return files[site]


def _monthly(data: bytes, variable: str):
    """readwus: 6F10.1. readres: six list-directed values on each half-year row."""
    lines = data.splitlines(keepends=True)
    reservoir = variable == "WURESN"
    if len(lines) < (37 if reservoir else 11):
        raise ValueError("Incomplete monthly water-use records.")
    for month in range(12):
        half, col = divmod(month, 6)
        if reservoir:
            n = 33 + 2 * half
            fields = list(re.finditer(rb"[^,\s]+", lines[n].partition(b"|")[0]))
            if len(fields) != 6:
                raise ValueError("Expected six reservoir withdrawal values per half-year.")
            start, end = fields[col].span()
        else:
            n = 3 + 2 * list(USES).index(variable) + half
            start, end = 10 * col, 10 * (col + 1)
        raw = lines[n][start:end].strip() or b"0"
        value = float(raw)
        if not reservoir and b"." not in raw and b"e" not in raw.lower():
            value /= 10
        yield n, start, end, value


def current_use(project: Project, variable: str, site: int) -> WaterUse:
    data = _water_path(project, variable, site).read_bytes()
    monthly = [r[3] for r in _monthly(data, variable)]
    fraction = float(data.splitlines()[36].split()[0]) if variable == "WURESN" else None
    return WaterUse(variable, site, monthly, fraction)


def _water_use(data: bytes, plan: WaterUse) -> bytes:
    lines = data.splitlines(keepends=True)
    for (n, start, end, old), value in reversed(list(zip(_monthly(data, plan.variable), plan.monthly))):
        if value == old:
            continue
        text = f"{value:.8f}".rstrip("0")
        if text.endswith("."):
            text += "0"
        if float(text) != value or (plan.variable != "WURESN" and len(text) > 10):
            raise ValueError("Water use does not fit the SWAT input field.")
        line = lines[n]
        body = line.rstrip(b"\r\n")
        lines[n] = body[:start].ljust(start) + text.encode().rjust(end-start) + body[end:] + line[len(body):]
    if plan.return_fraction is not None and float(lines[36].split()[0]) != plan.return_fraction:
        lines[36] = re.sub(rb"\S+", str(plan.return_fraction).encode(), lines[36], count=1)
    return b"".join(lines)


def existing_transfers(project: Project) -> dict[int, Transfer]:
    transfers = {}
    for cmd in project.commands:
        if cmd.code != 4:
            continue
        line, second = project.lines[cmd.line:cmd.line+2]
        ident = int(line[55:58])
        if ident in transfers or not 1 <= ident <= 100:
            raise ValueError("Editing a transfer requires distinct transfer IDs from 1 to 100.")
        amount = line[40:46]
        transfers[ident] = Transfer(cmd.node, cmd.number, cmd.inflow, cmd.subbasin, int(line[46:55]),
                                    float(amount) / (1 if b"." in amount else 1000),
                                    int(second[10:14]), int(second[14:18]), ident)
    return transfers


def _transfer(project: Project, plan: Transfer, lines: list, insert: dict, transfers: dict, nl: bytes):
    sites = {1: project.reaches, 2: project.reservoirs}
    source = sites[plan.source_type].get(plan.source)
    destination = sites[plan.destination_type].get(plan.destination)
    if not source or not destination:
        raise ValueError("Missing transfer source or destination in this model.")
    ident = plan.transfer_id
    if ident is not None:
        if ident not in transfers:
            raise ValueError(f"Transfer {ident} does not exist.")
        old = transfers[ident]
        if (old.source_type, old.source) != (plan.source_type, plan.source):
            raise ValueError("An existing transfer must retain its source routing position.")
        index = next(c.line for c in project.commands if c.code == 4 and int(project.lines[c.line][55:58]) == ident)
    else:
        ident = next((i for i in range(1, 101) if i not in transfers), None)
        if not ident:
            raise ValueError("No unused transfer slots (1–100).")
        index = source.line + 2 if plan.source_type == 1 else source.line
    # rchinit and resinit both consume vartran(:,number), regardless of destination type.
    if any(t.destination == plan.destination and k != ident for k, t in transfers.items()):
        raise ValueError("Another transfer already writes to this destination number.")
    order = [c for c in project.commands if c.code in (2, 3) and c.number == plan.destination]
    receiver = next((c for c in order if c.line >= index), order[0])
    if receiver != destination:
        raise ValueError("A different water body with the same number would consume the transfer first.")
    # transfer.f90 draws from reach outflow or reservoir storage plus its inflow.
    node = source.node if plan.source_type == 1 else source.inflow
    if node > 9999:
        raise ValueError("Transfer hydrograph exceeds the four-column input.")
    first = fig_command("transfer", 4, plan.source_type, plan.source, plan.destination_type, plan.destination)
    first += f"{real_field(plan.amount)}{plan.rule:9}{ident:3}"
    second = f"          {plan.first_month:4}{plan.last_month:4}{node:4}"
    if plan.transfer_id is not None:
        # Existing transfers can use a calibrated hydrograph and custom labels.
        # Leave those, original precision and comments untouched.
        for attr, start, end in (("destination_type", 28, 34), ("destination", 34, 40),
                                 ("amount", 40, 46), ("rule", 46, 55),
                                 ("first_month", 10, 14), ("last_month", 14, 18)):
            if getattr(old, attr) != getattr(plan, attr):
                record, i = (second, index+1) if end <= 18 else (first, index)
                lines[i] = lines[i][:start] + record[start:end].encode() + lines[i][end:]
    else:
        insert[index].extend([first.encode() + nl, second.encode() + nl])
    transfers[ident] = plan


def point_file(project: Project, code: int, ident: int) -> Path:
    commands = [c for c in project.commands if (c.code, c.number) == (code, ident)]
    if len(commands) != 1:
        raise ValueError("No unique matching point-source record.")

    def field(cmd):
        return project.lines[cmd.line+1][10:210 if cmd.code == 10 else 23].strip().lower()

    name = field(commands[0])
    path = _input_file(project.folder, name, "")
    cio = _input_file(project.folder, b"file.cio", ".cio").read_bytes().lower().splitlines()
    if (path.suffix.lower() not in (".dat", ".txt", ".ptf", ".pnt", ".rec", ".ps", ".day", ".mon", ".yr", ".hr")
            or any(name == row[:13].strip() for row in cio)):
        raise ValueError("Use a distinct point-source data file, not a model parameter file.")
    if sum(field(q) == name for q in project.commands if q.code in {*FREQUENCIES, 9, 14}) > 1:
        raise ValueError("Cannot replace a shared point-source input.")
    return path


def constant_loads(path: Path) -> list[float]:
    lines = path.read_bytes().splitlines()
    if len(lines) < 7 or len(lines[6].split()) != 18:
        raise ValueError("Expected 18 quantities on line 7 of the point-source file.")
    return [float(v) for v in lines[6].split()]


def _edit_constant(path: Path, values: list[float]) -> bytes:
    lines = path.read_bytes().splitlines(keepends=True)
    old = constant_loads(path)
    fields = list(re.finditer(rb"\S+", lines[6]))
    for i in reversed(range(len(values))):
        if old[i] != values[i]:
            a, b = fields[i].span()
            lines[6] = lines[6][:a] + f"{values[i]:.12g}".encode() + lines[6][b:]
    return b"".join(lines)


def water_updates(project: Project, plans: tuple) -> dict[Path, bytes]:
    """Collect only requested files. Insert routing commands without renumbering existing nodes."""
    updates = {}
    lines = list(project.lines)
    insert = defaultdict(list)
    nl = b"\r\n" if lines[0].endswith(b"\r\n") else b"\n"
    node = max(c.node for c in project.commands)
    numbers = {code: max((c.number for c in project.commands if c.code == code), default=0)
               for code in FREQUENCIES}
    occupied = {p.name.casefold() for p in project.folder.iterdir()}
    transfers = existing_transfers(project) if any(isinstance(p, Transfer) for p in plans) else {}
    for plan in plans:
        if isinstance(plan, WaterUse):
            path = _water_path(project, plan.variable, plan.site)
            data = updates[path] if path in updates else path.read_bytes()
            updates[path] = _water_use(data, plan)
        elif isinstance(plan, Transfer):
            _transfer(project, plan, lines, insert, transfers, nl)
        elif isinstance(plan, PointSource):
            code = plan.frequency
            try:
                records = point_records(plan, *simulation_period(project))
            except ValueError as error:
                raise ValueError(f"Check the point-source series against the simulation period: {error}") from error
            if plan.file_id is not None:
                path = point_file(project, code, plan.file_id)
                if code == 11:
                    updates[path] = _edit_constant(path, plan.records[0])
                    continue
                raw = path.read_bytes().splitlines(keepends=True)
                if len(raw) < 6 or (code == 10 and int(raw[4][:4]) != 0):
                    raise ValueError("Existing series has extra salt columns or nonstandard headers.")
                header = b"".join(raw[:6])
            else:
                reach = project.reaches.get(plan.reach)
                if not reach:
                    raise ValueError(f"Missing receiving reach {plan.reach}.")
                numbers[code] += 1
                number = numbers[code]
                node += 2
                if node > 999999 or number > 99999:
                    raise ValueError("Point-source routing ID exceeds SWAT field width.")
                name = f"ps{code:02}{number:05}.dat"
                if name in occupied:
                    raise ValueError(f"Cannot replace existing file {name}.")
                path = project.folder / name
                occupied.add(name)
                label = {6: "rechour", 7: "recmon", 8: "recyear", 10: "recday", 11: "reccnst"}[code]
                route = fig_command(label, code, node-1, number, 0, 0) + real_field(plan.area)
                old_input = int(lines[reach.line][28:34])
                combine = fig_command("add", 5, node, old_input, node-1)
                insert[reach.line].extend([route.encode() + nl, b"          " + name.encode() + nl,
                                           combine.encode() + nl])
                lines[reach.line] = _replace_field(lines[reach.line], 3, node)
                header = nl.join([b"SWATTools point source", b"", b"", b"", b"   0", b"", b""])
            updates[path] = header + nl.join(records) + nl
        else:
            raise ValueError("Unknown water management assignment.")
    if insert or lines != list(project.lines):
        updated = b"".join(b"".join(insert.get(i, [])) + row for i, row in enumerate(lines))
        _commands(tuple(updated.splitlines(keepends=True)))
        updates[project.figure] = updated
    return updates
