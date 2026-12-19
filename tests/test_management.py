"""Management codec, generation and selective TxtInOut edit regression tests."""
from __future__ import annotations

from dataclasses import replace
from pathlib import Path
import re

import pytest

from SWATTools.gui.config_persistence import save_gui_config
from SWATTools.model_setup import management_update, swat2012_writer as writer
from SWATTools.model_setup.main import PACKAGE_CONFIG
from SWATTools.model_setup.management import (
    ManagementPlan, database_rotation, edit_records, event_lines, parse_schedule, practice_lines, rotation_lines,
)
from SWATTools.model_setup.management_catalog import LABELS, MGT, OPS
from SWATTools.model_setup.management_project import (
    companion_settings, plan_edits, project_hrus, project_tables, setup_templates,
)
from SWATTools.model_setup.management_update import update_management
from SWATTools.model_setup.namelist import load_config
from SWATTools.model_setup.reservoir_scenario import create_scenario, read_project
from SWATTools.model_setup.water_management import PointSource, Transfer, WaterUse, periods
from SWATTools.model_setup.water_project import current_use, existing_transfers, simulation_period


def test_catalog_follows_active_reader_and_scheduler():
    code = Path(writer.__file__).parents[1] / "model_code"
    for filename, catalog in (("sched_mgt", MGT), ("readops", OPS)):
        source = (code / f"{filename}.f90").read_text(encoding="latin1")
        assert set(catalog) == {int(n) for n in re.findall(r"^\s*case\s*\((\d+)\)", source, re.I | re.M)} - {0}
        for op in catalog.values():
            assert set(op.slots.values()) <= LABELS.keys()


@pytest.mark.parametrize("dated,code", [(False, n) for n in MGT if n != 17] + [(True, n) for n in OPS])
def test_all_operations_round_trip(dated, code):
    op = (OPS if dated else MGT)[code]
    event = {"MGT_OP": code, **dict.fromkeys(op.slots.values(), 1)}
    if dated:
        event.update(MONTH=3, DAY=17, YEAR=2002)
    else:
        event.update(HUSC=1.2)
    lines = event_lines(event, dated)
    assert len(lines) == (4 if dated and code == 11 else 1)
    assert parse_schedule(lines, dated) == ([event] if dated else [[event]])


def test_fixed_fields_and_defaults():
    event = dict(MGT_OP=10, MONTH=6, DAY=12, IRR_SCA=2, IRR_DAYMIN=3, IRR_NOA=1234)
    line, = event_lines(event)
    assert line[1:6] == " 6 12"
    assert line[24:27] == "  2" and line[28:30] == " 3" and line[80:92] == "        1234"
    assert float(line[51:62]) == 25.4
    line, = event_lines(dict(MGT_OP=11, HUSC=.01, AFERT_ID=1))
    assert float(line[44:50]) == 250 and float(line[51:62]) == 350
    assert float(line[63:67]) == 1.3 and float(line[68:74]) == .8
    lines = practice_lines([dict(MGT_OP=10, MONTH=6, DAY=12, YEAR=2000, RO_BMP_BACT=100)])
    assert lines[0][11:15] == "2000" and lines[0][153:158].strip() == "100."
    rows = [dict(MGT_OP=1, YEAR=n, PLANT_ID=n, MONTH=3, DAY=21) for n in (1, 3)]
    result = rotation_lines(database_rotation(rows))
    assert len(result) == 5 and result[1] == result[2] == result[-1] == f"{17:18}"


@pytest.mark.parametrize("event", [
    dict(MGT_OP=1, HUSC=0.1, PLANT_ID=12345),
    dict(MGT_OP=3, HUSC=0.2, FERT_ID=1, FRT_SURFACE=1.5),
    dict(MGT_OP=5, MONTH=2, DAY=31),
    dict(MGT_OP=6, HUSC=float("nan"), TILLAGE_ID=1),
    dict(MGT_OP=9, HUSC=.5, MONTH=3, DAY=1),
    dict(MGT_OP=17), dict(MGT_OP=20),
])
def test_invalid_record_rejected(event):
    with pytest.raises(ValueError):
        rotation_lines([[event]])


def test_keep_record_formatting_and_unedited_columns():
    original = [b"          0.150  1    8          4643.00000   0.00     0.00000 0.00   0.00  0.00  note\r\n",
                b"          1.200  5                  0.00000\n", b"                17\r\n"]
    rotation = parse_schedule([s.decode().strip("\r\n") for s in original])
    rotation[0][0]["PLANT_ID"] = 21
    expected = [original[0][:19] + b"  21" + original[0][23:], *original[1:]]
    assert edit_records(original, rotation, False, b"\r\n") == expected
    rotation[0].insert(1, dict(MGT_OP=6, HUSC=.25, TILLAGE_ID=1))
    added = edit_records(original, rotation, False, b"\r\n")
    assert added[:1] + added[2:] == expected


@pytest.fixture
def setup(tmp_path, monkeypatch):
    inputs = load_config(PACKAGE_CONFIG, validate_weather=False, validate_executable=False)[0]
    gis = tmp_path / "GIS"
    gis.mkdir()
    (gis / "hrus.csv").write_text(
        "HRU_ID,Subbasin,LANDUSE,SOIL,LUSE_CODE,SOIL_NAME,AREA_HA,SLOPECLS,MEAN_SLOPE\n"
        "1,1,12,1,AGRL,BUK001,60,1,1\n2,1,12,1,AGRL,BUK001,40,2,12\n", encoding="utf-8")
    fields = dict(Subbasin=1, SubbasinR=0, Lat=51, Long_=10, Area=100, Elev=230, Sll=30,
                  Len1=300, Slo1=2, Wid1=2, Len2=250, Slo2=1, Wid2=3, Dep2=1)
    monkeypatch.setattr(writer, "load_features", lambda _: {1: fields})
    for name, row in (("rain", "1.5"), ("temp", "20,10")):
        (gis / f"{name}.csv").write_text(f"ID,NAME,LAT,LONG,ELEVATION\n1,{name},51,10,230\n")
        (gis / f"{name}.txt").write_text("20010101\n" + (row + "\n") * 730)
    return replace(inputs, precipitation_station_list=gis / "rain.csv", temperature_station_list=gis / "temp.csv",
                   climate_data_dir=gis), gis


ONE = "000010001.mgt"
TWO = "000010002.mgt"
PRACTICE = dict(MGT_OP=3, MONTH=3, DAY=1, YEAR=2002, CONT_CN=69, CONT_P=.6)


def test_setup_and_config(tmp_path, setup):
    inputs, gis = setup
    hrus, tables, template = setup_templates(gis, inputs.qswat_database)
    assert list(hrus) == [ONE, TWO]
    lines, _, extra = template(ONE)
    assert extra["RE"] == 50 and tables["plant"][19]
    rotation = parse_schedule(lines[30:])
    rotation.append([dict(MGT_OP=1, MONTH=4, DAY=11, PLANT_ID=19), dict(MGT_OP=5, MONTH=10, DAY=2)])
    plan = ManagementPlan([ONE], {"FILTERW": 4.5, "POT_FR": .6, "SDRAIN": 13000}, rotation, [PRACTICE])
    inputs = replace(inputs, management=(plan, WaterUse("WURCH", 1, [.15] * 12)))
    config = save_gui_config(inputs, output_root=tmp_path, outlet_lon=10, outlet_lat=51,
                             use_hyras=True, start_year=2001, end_year=2002, session_state={"dem_path": inputs.dem})
    assert load_config(config, validate_weather=False, validate_executable=False)[0].management == inputs.management
    output = tmp_path / "TxtInOut"
    writer.write_txtinout(inputs, gis, output)
    hrus = project_hrus(read_project(output))
    assert project_tables(output)["plant"][19] == tables["plant"][19]
    assert current_use(read_project(output), "WURCH", 1).monthly == [.15] * 12
    assert companion_settings(hrus[ONE])["SDRAIN"] == 13000
    assert companion_settings(hrus[ONE])["POT_FR"] == .6
    assert hrus[TWO].ops is hrus[TWO].drain is None
    assert parse_schedule(hrus[ONE].ops.read_text().splitlines()[1:], True) == [PRACTICE]
    changed = (output / ONE).read_text().splitlines()
    assert int(changed[28].split()[0]) == 2 and float(changed[13].split()[0]) == 4.5
    assert parse_schedule(changed[30:])[1][0]["PLANT_ID"] == 19
    assert (output / TWO).read_text().splitlines()[1:] == lines[1:]


@pytest.fixture
def project(tmp_path, setup):
    inputs, gis = setup
    output = tmp_path / "TxtInOut"
    writer.write_txtinout(inputs, gis, output)
    (output / "output.rch").write_bytes(b"untouched results\xff")
    return read_project(output)


def snapshot(folder):
    return {path.name: path.read_bytes() for path in folder.iterdir()}


def test_in_place_and_copy_only_change_selected_fields(tmp_path, project):
    rates = {ONE: 50, TWO: 125}
    for path, rate in rates.items():
        f = project.folder / path
        head = f.read_bytes().splitlines(keepends=True)[:30]
        row, = event_lines(dict(MGT_OP=3, HUSC=.5, FERT_ID=1, FRT_KG=rate))
        f.write_bytes(b"".join(head) + row.encode() + b"\r\n                17\r\n")
    before = snapshot(project.folder)
    rotation = parse_schedule(before[ONE].decode().splitlines()[30:])
    rotation[0][0]["FRT_SURFACE"] = .75
    plans = (ManagementPlan([ONE, TWO], rotation=rotation, edit_template=ONE),)
    edits = plan_edits(project, plans)
    assert snapshot(project.folder) == before
    assert {e.path.name for e in edits} == {ONE, TWO}
    copy = create_scenario(project, tmp_path / "copy", plans)
    assert snapshot(project.folder) == before
    backup = update_management(project, plans, edits)
    assert snapshot(backup) == {name: before[name] for name in rates}
    after = snapshot(project.folder)
    assert after == snapshot(copy)
    assert {name for name in after if after[name] != before[name]} == set(rates)
    for name, rate in rates.items():
        assert after[name] == before[name].replace(b"  0.20\r\n", b"  0.75\r\n")
        assert parse_schedule(after[name].decode().splitlines()[30:])[0][0]["FRT_KG"] == rate


def test_only_dated_record_changes_and_unlink(project):
    plans = (ManagementPlan([ONE], practices=[PRACTICE]),)
    backup = update_management(project, plans, plan_edits(project, plans))
    assert (backup / "new-files.txt").read_text().strip() == "000010001.ops"
    plans = (ManagementPlan([ONE], practices=[dict(PRACTICE, CONT_CN=70)]),)
    edits = plan_edits(project, plans)
    assert [e.path.suffix for e in edits] == [".ops"]
    update_management(project, plans, edits)
    plans = (ManagementPlan([ONE], practices=[]),)
    edits = plan_edits(project, plans)
    assert [e.path.suffix for e in edits] == [".sub"]
    update_management(project, plans, edits)
    assert project_hrus(project)[ONE].ops is None


def test_conflict_and_failed_write_restore_project(project, monkeypatch):
    plans = (ManagementPlan([ONE], {"BIOMIX": .45}, practices=[PRACTICE]),)
    edits = plan_edits(project, plans)
    path = project.folder / ONE
    path.write_bytes(path.read_bytes().replace(b"0.20", b"0.30"))
    with pytest.raises(ValueError, match="changed"):
        update_management(project, plans, edits)
    edits = plan_edits(project, plans)
    before = snapshot(project.folder)
    original = management_update.os.replace

    def fail_link(source, destination):
        if destination.suffix == ".sub":
            raise PermissionError("locked")
        original(source, destination)

    monkeypatch.setattr(management_update.os, "replace", fail_link)
    with pytest.raises(PermissionError, match="locked"):
        update_management(project, plans, edits)
    assert snapshot(project.folder) == before


def test_bad_ids_and_duplicated_targets_leave_no_copy(project, tmp_path):
    plans = (ManagementPlan([ONE], rotation=[[dict(MGT_OP=1, HUSC=.2, PLANT_ID=9999)]]),)
    with pytest.raises(ValueError, match="PLANT_ID"):
        create_scenario(project, tmp_path / "failed", plans)
    assert not (tmp_path / "failed").exists()
    with pytest.raises(ValueError, match="repeated HRU"):
        plan_edits(project, (ManagementPlan([ONE, ONE], {"CN2": 78}),))


def test_implicit_irrigation_source_must_exist(project):
    event = dict(MGT_OP=2, MONTH=6, DAY=5, IRR_SC=1, IRR_AMT=10.)
    with pytest.raises(ValueError, match="explicit source ID"):
        plan_edits(project, (ManagementPlan([TWO], rotation=[[event]]),))
    edits = plan_edits(project, (ManagementPlan([TWO], rotation=[[dict(event, IRR_NO=1)]]),))
    assert edits[0].after.splitlines()[30][80:92].strip() == b"1"


def test_unlinked_files_are_preserved(project):
    old = project.folder / "000010001.sdr"
    old.write_bytes(b"detached input")
    plans = (ManagementPlan([ONE], {"SDRAIN": 13000}),)
    update_management(project, plans, plan_edits(project, plans))
    hru = project_hrus(project)[ONE]
    assert hru.drain != old and old.read_bytes() == b"detached input"
    assert companion_settings(hru)["SDRAIN"] == 13000


def test_water_use_preserves_unedited_months(project):
    values = [.0] * 12
    values[8] = -.12
    plans = (WaterUse("WUSHAL", 1, values), WaterUse("WURCH", 1, [.1] * 12))
    edits = plan_edits(project, plans)
    assert [e.path.suffix for e in edits] == [".wus"]
    update_management(project, plans, edits)
    assert current_use(project, "WUSHAL", 1).monthly == values
    assert current_use(project, "WURCH", 1).monthly == [.1] * 12
    assert current_use(project, "WUDEEP", 1).monthly == [.0] * 12
    assert not plan_edits(project, plans)


@pytest.mark.parametrize("frequency", [7, 8, 10, 11])
def test_point_source_routing_and_series(project, tmp_path, frequency):
    records = [[123, 0, 0, 0, 1] + [0] * 13 for _ in periods(frequency, *simulation_period(project))]
    plans = (PointSource(frequency, 1, 0., records),)
    copy = create_scenario(project, tmp_path / "source", plans)
    updated = read_project(copy)
    assert updated.reaches[1].inflow != project.reaches[1].inflow
    assert updated.reaches[1].node == project.reaches[1].node
    path = copy / f"ps{frequency:02}00001.dat"
    assert len(path.read_bytes().splitlines()) == len(records) + 6
    new = [list(r) for r in records]
    new[0][0] = 456
    edits = plan_edits(updated, (PointSource(frequency, 0, 0., new, 1),))
    assert [e.path for e in edits] == [path]
    assert edits[0].after == edits[0].before.replace(b"123 0 0 0 1 ", b"456 0 0 0 1 ", 1)


def test_reservoir_use_and_transfer(project, tmp_path):
    from SWATTools.model_setup.reservoir import Reservoir

    model = read_project(create_scenario(project, tmp_path / "res", Reservoir(1, 1, 100, 2, 200)))
    plans = (WaterUse("WURESN", 1, [.05] * 12, .2), Transfer(1, 1, 2, 1, 1, .2, 4, 8))
    edited = read_project(create_scenario(model, tmp_path / "water", plans))
    assert current_use(edited, "WURESN", 1) == plans[0]
    transfer = existing_transfers(edited)[1]
    assert transfer == replace(plans[1], transfer_id=1)
    edits = plan_edits(edited, (replace(transfer, amount=.4),))
    assert len(edits) == 1 and edits[0].path == edited.figure
    assert edits[0].after == edits[0].before.replace(b"0.2", b"0.4")


def test_subdaily_requires_model_timestep(project):
    with pytest.raises(ValueError, match="subdaily"):
        plan_edits(project, (PointSource(6, 1, 0, [[1] * 18]),))


def test_setup_reservoirs_are_inside_management():
    from streamlit.testing.v1 import AppTest

    app = AppTest.from_file(str(Path(writer.__file__).parents[1] / "gui" / "app.py"), default_timeout=30)
    app.query_params["stage"] = "model"
    app.run()
    assert not app.exception
    sections = {section.label: section for section in app.sidebar.expander}
    assert any(b.label == "Water management" for b in sections["5. Management"].button)
    assert not any(s.label == "Reservoirs" for s in sections["5. Management"].expander)
    assert not any(s.label == "Reservoirs" for s in sections["6. Write SWAT input"].expander)


def _management_app(setup, monkeypatch, ready=True):
    from streamlit.testing.v1 import AppTest
    from SWATTools.gui import reservoir_view

    inputs, folder = setup
    (folder / "riv1.dbf").touch()
    monkeypatch.setattr(reservoir_view, "_reach_ids", lambda path, revision: [1, 2])
    return AppTest.from_string(f"""
from pathlib import Path
import streamlit as st
from SWATTools.gui.management_view import setup_management
with st.sidebar.expander("5. Management"):
    st.session_state["reservoirs"], st.session_state["assigned"] = setup_management(
        Path({str(folder)!r}), Path({str(inputs.qswat_database)!r}), 2001, 2002, (), (), False, hru_ready={ready})
""", default_timeout=30).run()


def test_reservoir_dialog_before_hrus(setup, monkeypatch):
    app = _management_app(setup, monkeypatch, ready=False)
    assert app.button(key="edit_management").label == "Water management"
    app.button(key="edit_management").click().run()
    assert app.radio[0].value == "Reservoirs"
    app.multiselect[0].select(2).run()
    save = lambda: next(w for w in app.button if w.label == "Save reservoirs")
    assert save().disabled
    for w in app.number_input:
        if w.label.startswith("Principal"):
            w.set_value(10.)
        elif w.label.startswith("Emergency"):
            w.set_value(20.)
    app.run()
    save().click().run()
    assert not app.exception
    reservoir, = app.session_state["reservoirs"]
    assert reservoir.reach == 2 and reservoir.principal_volume_m3 == 10
    app.button(key="edit_management").click().run()
    assert app.multiselect[0].value == [2]
    app.multiselect[0].unselect(2).run()
    save().click().run()
    assert app.session_state["reservoirs"] == ()


def test_setup_editor_uses_database_and_assigns_rotation(setup, monkeypatch):
    app = _management_app(setup, monkeypatch)
    app.button(key="edit_management").click().run()
    app.radio[0].set_value("HRU management").run()
    next(w for w in app.checkbox if w.label.startswith("Edit crop rotation")).check().run()
    next(w for w in app.button if w.label == "Duplicate year").click().run()
    next(w for w in app.button if w.label == "Assign to selected HRUs").click().run()
    assert not app.exception and not app.error
    plan, = app.session_state["assigned"]
    assert plan.targets == [ONE]
    assert len(plan.rotation) == 2 and plan.rotation[0] == plan.rotation[1]
    assert plan.rotation[0][0]["PLANT_ID"] == 2


def test_scenario_editor_updates_only_previewed_input(project):
    from streamlit.testing.v1 import AppTest

    before = snapshot(project.folder)
    app = AppTest.from_string(f"""
import streamlit as st
from SWATTools.gui.scenario_view import render_scenario
st.session_state.setdefault("scenario_folder", {str(project.folder)!r})
render_scenario(False)
""", default_timeout=30).run()
    app.radio(key="scenario_type").set_value("Management").run()
    next(w for w in app.multiselect if w.label == "Settings to override").select("FILTERW").run()
    next(w for w in app.number_input if "FILTERW" in w.label).set_value(7.5).run()
    next(w for w in app.button if w.label == "Assign to selected HRUs").click().run()
    assert not app.error and not app.exception
    assert snapshot(project.folder) == before
    assert app.selectbox(key="_management_compare").options == [ONE]
    next(w for w in app.button if w.label == "Update TxtInOut").click().run()
    assert not app.exception and not app.error
    after = snapshot(project.folder)
    assert {name for name in after if after[name] != before[name]} == {ONE}
    assert float(after[ONE].splitlines()[13].split()[0]) == 7.5
