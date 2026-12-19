"""Create SWAT2012 reservoir scenarios without regenerating calibrated inputs."""
from __future__ import annotations

import shutil
import tempfile
from dataclasses import dataclass
from pathlib import Path

from .management import Assignment
from .reservoir import Reservoir
from .swat2012_writer import fig_command, save, swat_name


# readfig.f90: ten label columns followed by six-column integer fields.
# SAVE and SAVECONC read IHOUT; they don't produce a new hydrograph.
_INPUT_FIELDS = {2: (3,), 3: (3,), 5: (2, 3), 9: (1,), 14: (1,)}
_PRODUCERS = {1, 2, 3, 5, 6, 7, 8, 10, 11, 13}


@dataclass(frozen=True)
class Command:
    line: int
    code: int
    node: int
    number: int
    inflow: int
    subbasin: int


@dataclass(frozen=True)
class Project:
    folder: Path
    figure: Path
    year: int
    lines: tuple[bytes, ...]
    commands: tuple[Command, ...]
    reaches: dict[int, Command]
    reservoirs: dict[int, Command]
    files: dict[int, Path]

    def upstream_reach(self, reservoir_id: int) -> int | None:
        """Find the reach feeding this reservoir directly, if any."""
        node = self.reservoirs[reservoir_id].inflow
        return next((r for r, cmd in self.reaches.items() if cmd.node == node), None)

    def available_reaches(self) -> list[int]:
        """Exclude reach outlets with an existing reservoir."""
        occupied = {cmd.inflow for cmd in self.reservoirs.values()}
        return sorted(r for r, cmd in self.reaches.items() if cmd.node not in occupied)


def _input_file(folder: Path, field: bytes, suffix: str) -> Path:
    name = field.strip().decode("cp1252")
    if not name.lower().endswith(suffix) or any(c in name for c in "/\\:"):
        raise ValueError(f"Invalid {suffix} filename: {name!r}")
    path = folder / name
    if not path.is_file():
        matches = [p for p in folder.iterdir() if p.name.casefold() == name.casefold()]
        if len(matches) != 1 or not matches[0].is_file():
            raise ValueError(f"Missing or ambiguous project file: {name}")
        path = matches[0]
    if path.is_symlink():
        raise ValueError(f"Linked input is not supported: {name}")
    return path


def _commands(lines: tuple[bytes, ...]) -> tuple[Command, ...]:
    commands = []
    nodes = set()
    i = 0
    while i < len(lines):
        line = lines[i]
        if line.startswith(b"*"):
            i += 1
            continue
        try:
            if not line[10:16].strip():
                raise ValueError
            cmd = Command(i, *(int(line[j:j+6].strip() or b"0") for j in range(10, 40, 6)))
        except ValueError:
            raise ValueError(f"Invalid SWAT2012 routing fields at line {i+1}.") from None
        if cmd.code == 0:
            return tuple(commands)
        if cmd.code not in _PRODUCERS | {4, 9, 14}:
            raise ValueError(f"Unsupported routing command {cmd.code} at line {i+1}.")
        for field in _INPUT_FIELDS.get(cmd.code, ()):
            if (cmd.node, cmd.number, cmd.inflow)[field-1] not in nodes:
                raise ValueError(f"Unknown input hydrograph at line {i+1}.")
        if cmd.code in _PRODUCERS:
            if cmd.node <= 0 or cmd.node in nodes:
                raise ValueError(f"Invalid or reused hydrograph at line {i+1}.")
            nodes.add(cmd.node)
        commands.append(cmd)
        i += 1 if cmd.code == 5 else 2
    raise ValueError("Missing FINISH in the routing file.")


def read_project(folder: Path) -> Project:
    """Read the active figure and simulation year, not an inventory of stray .res files."""
    folder = folder.expanduser().resolve()
    if not folder.is_dir():
        raise ValueError("Select an existing TxtInOut folder containing file.cio.")
    cio = _input_file(folder, b"file.cio", ".cio").read_bytes().splitlines()
    if len(cio) < 9:
        raise ValueError("Incomplete SWAT2012 file.cio.")
    figure = _input_file(folder, cio[6][:13], ".fig")
    year = int(cio[8].split(b"|")[0].strip())
    if not 1 <= year <= 9999:
        raise ValueError("Invalid simulation start year in file.cio.")
    lines = tuple(figure.read_bytes().splitlines(keepends=True))
    commands = _commands(lines)
    reaches = {c.number: c for c in commands if c.code == 2}
    reservoirs = {c.number: c for c in commands if c.code == 3}
    if not reaches or len(reaches) != sum(c.code == 2 for c in commands):
        raise ValueError("Expected distinct reach IDs in the routing file.")
    if sorted(reservoirs) != list(range(1, 1 + sum(c.code == 3 for c in commands))):
        raise ValueError("Reservoir IDs must be unique and numbered from 1.")
    files = {n: _input_file(folder, lines[c.line+1][10:23], ".res")
             for n, c in reservoirs.items()}
    return Project(folder, figure, year, lines, commands, reaches, reservoirs, files)


def _shared_settings(project: Project, omit: int | None = None) -> tuple[int, int]:
    # readres.f90 reads these into scalars, so the last supplied value in
    # routing order governs *all* reservoirs. Older .res files may end early.
    steps, nutrients = 24, 0
    for number, path in project.files.items():
        if number == omit:
            continue
        rows = path.read_bytes().splitlines()
        if len(rows) >= 41 and rows[40].strip():
            steps = int(rows[40].split()[0])
            if steps <= 0:
                steps = 24
        if len(rows) >= 48 and rows[47].strip():
            nutrients = int(rows[47].split()[0])
    return steps, nutrients


def _check_dependencies(project: Project, affected: set[int]) -> None:
    for c in project.commands:
        if c.code == 4 and ((c.node == 2 and c.number in affected) or
                            (c.inflow == 2 and c.subbasin in affected)):
            raise ValueError("A water transfer references a removed or renumbered reservoir.")
    # readmgt.f90: IRRSC/IRRNO defaults and overrides for operations 2 and 10.
    for path in project.folder.iterdir():
        if path.suffix.lower() != ".mgt":
            continue
        lines = path.read_bytes().splitlines()
        if len(lines) < 20:
            continue
        source = lines[18].split(b"|")[0].strip()
        location = lines[19].split(b"|")[0].strip()
        pairs = [(source, location)]
        for row in lines[30:]:
            if row[16:18].strip() in (b"2", b"10"):
                sc, number = row[24:27].strip(), row[80:92].strip()
                pairs.append((sc if int(sc or 0) > 0 else source,
                              number if int(number or 0) > 0 else location))
        for sc, number in pairs:
            if sc.lstrip(b"+0") == b"2" and (int(number or 0) <= 0 or int(number) in affected):
                raise ValueError(f"Reservoir irrigation in {path.name} prevents safe removal.")


def _replace_field(line: bytes, field: int, value: int) -> bytes:
    start = 10 + field * 6
    return line[:start] + f"{value:6d}".encode() + line[start+6:]


def _edit(project: Project, target: Path, change: Reservoir | int) -> None:
    lines = list(project.lines)
    if isinstance(change, Reservoir):
        if change.reach not in project.available_reaches():
            raise ValueError("Select a reach without a reservoir.")
        route = project.reaches[change.reach]
        sub = route.subbasin or change.reach
        if not any(c.code == 1 and c.number == sub for c in project.commands):
            raise ValueError(f"No matching subbasin for reach {change.reach}.")
        name = swat_name(change.reach) + ".res"
        if any(p.name.lower() == name for p in target.iterdir()):
            raise ValueError(f"{name} already exists. No files were overwritten.")
        steps, nutrients = _shared_settings(project)
        records = change.input_lines(project.year, subbasin=sub, nostep=steps, ires_nut=nutrients)
        save(target / name, records)
        old = route.node
        new = max(c.node for c in project.commands) + 1
        if new > 999999:
            raise ValueError("No free six-column hydrograph ID.")
        command = fig_command("routres", 3, new, len(project.reservoirs)+1, old)
        newline = b"\r\n" if lines[route.line].endswith(b"\r\n") else b"\n"
        lines[route.line+1] += command.encode() + newline + b"          " + name.encode() + newline
    else:
        if change not in project.reservoirs:
            raise ValueError("Select an existing reservoir.")
        last = len(project.reservoirs)
        if last > 1 and _shared_settings(project) != _shared_settings(project, omit=change):
            raise ValueError("Removal would change shared NOSTEP or IRES_NUT for other reservoirs.")
        _check_dependencies(project, {change, last})
        removed = project.reservoirs[change]
        old, new = removed.node, removed.inflow
        lines[removed.line] = lines[removed.line+1] = b""
        if change != last:
            # getallo.f90 sizes reservoir arrays by count, not the largest ID.
            index = project.reservoirs[last].line
            lines[index] = _replace_field(lines[index], 2, change)
        path = project.files[change]
        if list(project.files.values()).count(path) == 1:
            (target / path.name).unlink()

    for c in project.commands:
        for field in _INPUT_FIELDS.get(c.code, ()):
            if (c.node, c.number, c.inflow)[field-1] == old:
                lines[c.line] = _replace_field(lines[c.line], field, new)
    (target / project.figure.name).write_bytes(b"".join(lines))


def create_scenario(project: Project, destination: Path,
                    change: Reservoir | int | tuple[Assignment, ...]) -> Path:
    """Apply a reservoir change or HRU plans to a new, independent TxtInOut."""
    destination = destination.expanduser().resolve()
    if destination.is_relative_to(project.folder) or destination.exists():
        raise ValueError("Choose a new scenario folder outside the source project.")
    with tempfile.TemporaryDirectory(dir=destination.parent) as tmp:
        target = Path(tmp) / "TxtInOut"
        shutil.copytree(project.folder, target, symlinks=True)
        if any(p.is_symlink() or p.is_junction() for p in target.rglob("*")):
            raise ValueError("Linked project files are not supported.")
        copied = read_project(target)
        if copied.lines != project.lines or copied.year != project.year or copied.figure.name != project.figure.name:
            raise ValueError("The source project changed. Reload it before saving.")
        if isinstance(change, tuple):
            from .management_project import apply_management

            apply_management(copied, change)
        else:
            _edit(copied, target, change)
        read_project(target)
        target.rename(destination)
    return destination
