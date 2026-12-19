"""Fixed-width routing edits must preserve all unrelated SWAT input bytes."""
from __future__ import annotations

from io import BytesIO
from pathlib import Path
from zipfile import ZipFile

import pytest

from SWATTools.model_setup.reservoir import Reservoir
from SWATTools.model_setup.reservoir_scenario import create_scenario, read_project
from SWATTools.model_setup.swat2012_writer import fig_command, write_figure


@pytest.fixture
def baseline(tmp_path: Path) -> Path:
    folder = tmp_path / "source"
    folder.mkdir()
    (folder / "file.cio").write_bytes(b"header\r\n" * 6 + b"network.fig\r\n 10 | NBYR\r\n 1998 | IYR\r\n")
    write_figure(folder, {1: 2, 2: 0})
    fig = folder / "fig.fig"
    lines = fig.read_bytes().splitlines()
    (folder / "network.fig").write_bytes(b"* original \xe4\r\n" + b"\r\n".join(lines))
    fig.unlink()
    (folder / "000010001.mgt").write_bytes(b"\n" * 18 + b"0 | IRRSC\n0 | IRRNO\n")
    (folder / "000010001.sol").write_bytes(b"calibrated \xfc\r\n")
    (folder / "unused.res").write_bytes(b"not routed")
    return folder


def _snapshot(folder: Path) -> dict[str, bytes]:
    return {p.relative_to(folder).as_posix(): p.read_bytes() for p in folder.rglob("*") if p.is_file()}


@pytest.mark.parametrize("reach", [1, 2])
def test_add_remove_round_trip(baseline, tmp_path, reach):
    original = _snapshot(baseline)
    project = read_project(baseline)
    reservoir = Reservoir(reach, 5, 100000, 10, 200000, 40000, 0.3)
    added = create_scenario(project, tmp_path / "added", reservoir)
    result = read_project(added)
    assert result.upstream_reach(1) == reach
    assert reach not in result.available_reaches()
    assert result.files[1].read_bytes().splitlines()[3].strip() == b"1998 | IYRES"
    assert result.files[1].read_bytes().splitlines()[7].strip() == b"10 | RES_PVOL"
    node = result.reservoirs[1].node
    assert any((c.code == 5 and c.inflow == node) if reach == 1 else
               (c.code == 14 and c.node == node) for c in result.commands)
    snapshot = _snapshot(added)
    assert {k for k in snapshot if original.get(k) != snapshot[k]} == {"network.fig", result.files[1].name}
    with pytest.raises(ValueError):
        create_scenario(result, tmp_path / "duplicate", reservoir)
    restored = create_scenario(result, tmp_path / "removed", 1)
    assert _snapshot(restored) == _snapshot(baseline) == original
    assert _snapshot(added) == snapshot


def test_multiple_reservoirs(baseline, tmp_path):
    first = create_scenario(read_project(baseline), tmp_path / "first", Reservoir(1, 1, 20, 2, 40))
    path = read_project(first).files[1]
    path.write_bytes(path.read_bytes().replace(b"24 | NOSTEP", b"12 | NOSTEP"))
    both = create_scenario(read_project(first), tmp_path / "both", Reservoir(2, 4, 6000, 5, 8000))
    project = read_project(both)
    assert b"12 | NOSTEP" in project.files[2].read_bytes()
    remaining = read_project(create_scenario(project, tmp_path / "remaining", 1))
    assert remaining.upstream_reach(1) == 2
    assert remaining.files[1].read_bytes() == project.files[2].read_bytes()
    assert remaining.available_reaches() == [1]


@pytest.mark.parametrize("dependency", ["transfer", "irrigation"])
def test_block_dependent_removal(baseline, tmp_path, dependency):
    added = create_scenario(read_project(baseline), tmp_path / "added", Reservoir(1, 1, 20, 2, 40))
    if dependency == "transfer":
        fig = added / "network.fig"
        transfer = fig_command("transfer", 4, 2, 1, 1, 2).encode()
        fig.write_bytes(fig.read_bytes().replace(b"finish", transfer + b"\r\n 1 12 0\r\nfinish"))
    else:
        (added / "000010001.mgt").write_bytes(b"\n" * 18 + b"2 | IRRSC\n1 | IRRNO\n")
    with pytest.raises(ValueError, match=dependency):
        create_scenario(read_project(added), tmp_path / "unsafe", 1)
    assert not (tmp_path / "unsafe").exists()


def test_never_overwrite_existing_files(baseline, tmp_path):
    (baseline / "000010000.res").write_bytes(b"unreferenced data")
    original = _snapshot(baseline)
    for target in (baseline, baseline / "nested", tmp_path, tmp_path / "collision"):
        with pytest.raises(ValueError):
            create_scenario(read_project(baseline), target, Reservoir(1, 1, 20, 2, 40))
    assert _snapshot(baseline) == original
    assert not (tmp_path / "collision").exists()


def test_zip_project(baseline, tmp_path):
    from SWATTools.gui.app_support import session_zip
    from SWATTools.gui.scenario_view import _unpack

    target = tmp_path / "uploaded"
    target.mkdir()
    (baseline / "weather").mkdir()
    (baseline / "weather/rain.pcp").write_bytes(b"precipitation")
    with ZipFile(BytesIO(session_zip({"TxtInOut": baseline}))) as archive:
        _unpack(archive, target)
    assert _snapshot(target) == _snapshot(baseline)
    assert (target / "weather/rain.pcp").read_bytes() == b"precipitation"
    unsafe = BytesIO()
    with ZipFile(unsafe, "w") as archive:
        archive.writestr("TxtInOut/../escape", b"bad")
        archive.writestr("TxtInOut/file.cio", b"")
    with ZipFile(unsafe) as archive, pytest.raises(ValueError, match="Unsafe"):
        _unpack(archive, target)
    assert not (tmp_path / "escape").exists()
