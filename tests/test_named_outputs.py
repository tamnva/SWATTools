"""Named SWAT selections, fixed-width headings and calibration UI."""

from __future__ import annotations

from datetime import date
import json
from pathlib import Path
import re

import pandas as pd
import pytest

from SWATTools.run_model.output_catalogue import CATALOGUE, SELECTION_COLUMNS, output_catalogue, validate_outputs
from SWATTools.run_model.selection_json import read_selection, selection_json
from SWATTools.run_model.config import _read_output_extraction, run_swat_from_config
from SWATTools.run_model.observed_file_names import observed_file_names
from SWATTools.run_model.rswat_compat import get_number_output_var, read_output_file, read_watout_file

USER_DATA = CATALOGUE.parent.parent / "user_data"


@pytest.mark.parametrize("filename", ["user_outputs.json", "user_parameters.json"])
def test_json_selection_roundtrip(tmp_path, filename):
    table = read_selection(USER_DATA / filename)
    path = tmp_path / filename
    path.write_text(selection_json(table), encoding="utf-8")
    pd.testing.assert_frame_equal(read_selection(path), table)
    rows = json.loads(path.read_text(encoding="utf-8"))
    if "location" in table:
        assert all(isinstance(row["location"], list) for row in rows)
    else:
        assert all(isinstance(row["Min"], (int, float)) for row in rows)


def test_inline_and_file_output_locations_match(tmp_path):
    rows = json.loads((USER_DATA / "user_outputs.json").read_text())
    rows.append({"output_file": "output.sub", "column_name": "et_mm", "location": [1, 2]})
    path = tmp_path / "outputs.json"
    path.write_text(json.dumps(rows))
    inline = _read_output_extraction({"output_extraction": rows}, None)
    pd.testing.assert_frame_equal(inline, read_selection(path))
    assert inline.location.tolist() == ["", "1", "1,2"]


def test_three_column_defaults_and_legacy_import():
    defaults = read_selection(USER_DATA / "user_outputs.json")
    assert defaults.columns.tolist() == ["output_file", "column_name", "location"]
    assert get_number_output_var(defaults)["n_output_var"] == len(observed_file_names(defaults)) == 2
    assert observed_file_names(defaults)["Observed file name"].tolist() == [
        "flow_cms_outlet.csv", "flow_out_cms_1.csv",
    ]
    legacy = [{"FileType": "output.rch", "FileName": "output.rch", "Column": "7,8", "Reach": "1*1,2"}]
    converted = _read_output_extraction({"output_extraction": legacy}, None)
    assert converted.columns.tolist() == defaults.columns.tolist()
    assert converted.iloc[0].tolist() == ["output.rch", "7,8", "1*1,2"]
    assert observed_file_names(converted).equals(observed_file_names(pd.DataFrame(legacy)))
    with pytest.raises(ValueError, match="output_file"):
        _read_output_extraction({"output_extraction": [
            {"output_file": "../output.rch", "column_name": "flow_out_cms", "location": "1"}
        ]}, None)


@pytest.mark.parametrize("file,name,location,field", [
    ("unknown.dat", "flow_cms", "", "output_file"),
    ("output.rch", "et_mm", "1", "column_name"),
    ("output.rch", "flow_in_cms", "1", "not printed"),
    ("output.rch", "99", "1", "column_name"),
    ("output.rch", "flow_out_cms", "1,3", "location"),
    ("output.sub", "et_mm", "0", "location"),
    ("output.hru", "et_mm", "88", "location"),
    ("output.sub", "et_mm", "1.5", "location"),
    ("output.sub", "et_mm", "1,,2", "location"),
    ("output.sub", "et_mm", "", "location"),
    ("watout.dat", "flow_cms", "1", "location"),
])
def test_config_rejects_bad_outputs_before_creating_workers(tmp_path, file, name, location, field):
    model = tmp_path / "model"
    model.mkdir()
    (model / "file.cio").write_text("Reach output variables:\n2 0 0\n")
    (model / "000010000.rte").touch()
    (model / "swat.exe").touch()
    table = pd.DataFrame([["output.rch", "flow_out_cms", "1"], [file, name, location]],
                         columns=SELECTION_COLUMNS)
    (tmp_path / "extract.json").write_text(selection_json(table), encoding="utf-8")
    config = {"model_dir": "model", "swat_executable": "model/swat.exe", "output_dir": "runs",
              "input_parameters": {"random_LHS": {"n_parameter_sets": 1, "seed": 1}},
              "output_extraction": "extract.json"}
    path = tmp_path / "config.json"
    path.write_text(json.dumps({"model_run": config}))
    with pytest.raises(ValueError, match=f"row 2.*{field}"):
        run_swat_from_config(path)
    assert not (tmp_path / "runs").exists()


@pytest.mark.parametrize("mode,key", [("Manual", "calibration_run_manual"),
                                      ("Automatic", "calibration_run_automatic")])
def test_gui_blocks_invalid_location(tmp_path, mode, key):
    from streamlit.testing.v1 import AppTest

    (tmp_path / "file.cio").touch()
    app = AppTest.from_string("""
from SWATTools.gui.calibration_view import render_calibration_content
render_calibration_content()
""", default_timeout=45)
    table = pd.DataFrame([["output.rch", "flow_out_cms", "999"]], columns=SELECTION_COLUMNS)
    for k, v in {"active_section": 4, "run_mode": mode, "txtinout_folder": str(tmp_path),
                 "outputs": table, "observed_data": {"outputs": table}}.items():
        app.session_state["calibration_" + k] = v
    app.run().button(key=key).click().run()
    assert not app.exception
    assert any("unknown location '999'" in error.value for error in app.error)


def test_validate_grouped_locations_and_outlet(tmp_path):
    (tmp_path / "file.cio").write_text("Reach output variables:\n2 1 0\n")
    for i in [1, 3]:
        (tmp_path / f"{i:05}0000.rte").touch()
    table = pd.DataFrame([["output.rch", "flow_out_cms,flow_in_cms", "1,3*3"],
                          ["watout.dat", "flow_cms", ""]], columns=SELECTION_COLUMNS)
    assert validate_outputs(table, tmp_path).equals(table)


def test_observations_match_by_name_not_upload_order(tmp_path):
    from SWATTools.run_model.behavioral import read_behavioral_observations
    from SWATTools.run_model.objectives import calculate_performance_table
    from SWATTools.run_model.rswat_compat import prepare_observed_data

    names = ["flow_cms_outlet.csv", "et_mm_2.csv"]
    files = []
    for i, name in enumerate(names, 1):
        data = pd.DataFrame({"date": pd.date_range("2000-01-01", periods=6),
                             "value": [i * v for v in range(1, 7)]})
        simulated = tmp_path / f"{Path(name).stem}_worker_1.csv"
        data.assign(parameterset=1).to_csv(simulated, index=False)
        files.append(str(simulated))
        data.assign(calibration_or_validation=["calibration"] * 3 + ["validation"] * 3).to_csv(
            tmp_path / name, index=False)
    manifest = {"completed": True, "output_files": files, "observed_filenames": names}
    uploads = [tmp_path / name for name in reversed(names)]
    assert not prepare_observed_data(uploads)["message"]
    scores = calculate_performance_table(uploads, manifest)
    assert len(scores) == 4 and scores.nse.eq(1).all()
    assert read_behavioral_observations(uploads, 2, manifest).value.tolist() == [2, 4, 6, 8, 10, 12]


def test_catalogue_matches_fortran():
    assert CATALOGUE.read_text(encoding="utf-8").splitlines()[0] == "output_file,column_name,description,unit"
    source = (CATALOGUE.parents[2] / "model_code" / "header.f90").read_text(encoding="utf-8")
    catalogue = output_catalogue()
    for (file, name), variable in catalogue.items():
        assert re.fullmatch("[a-z0-9_]+", name)
        assert variable.description
    for ext, key in [("rch", "hedr"), ("sub", "hedb"), ("hru", "heds")]:
        block = source.split(f"%{key} = (/")[1].split("/)")[0]
        headers = re.findall(r'"([^"]+)"', block)
        assert len(headers) == sum(file == f"output.{ext}" and name != "gis" for file, name in catalogue)


def test_reordered_calendar_reach_and_legacy_positions(tmp_path: Path):
    (tmp_path / "file.cio").write_text("1 | ICALEN: calendar\nReach output variables:\n2 43 0\n")
    path = tmp_path / "output.rch"
    path.write_text("\n" * 8 + "incorrect headings\nREACH 4 0 1 1 2000 10 3.25 14\n")
    flow, nitrogen, legacy = read_output_file(
        path, ["flow_out_cms", "tot_n_kg", 8], [[4], [4], [4]])
    assert flow.tolist() == legacy.tolist() == [3.25]
    assert nitrogen.tolist() == [14]
    with pytest.raises(ValueError, match="missing or ambiguous"):
        read_output_file(path, ["flow_in_cms"], [[4]])


@pytest.mark.parametrize("ext,marker,ids,prefix", [
    ("sub", "Subbasin", "4 3", "BIGSUB    1        0 "),
    ("hru", "HRU", "6 5", "FRSE    1 000010001    1    0 "),
    ("rch", "Reach", "2 1", "REACH    1        0 "),
])
@pytest.mark.parametrize("code", [0, 2])
def test_summaries_and_missing_headers(tmp_path, ext, marker, ids, prefix, code):
    (tmp_path / "file.cio").write_text(f"{code} | IPRINT: frequency\n{marker} output variables:\n{ids} 0\n")
    path = tmp_path / f"output.{ext}"
    periods = ["1", "2", "2000", "2.0"] if code == 0 else ["2000", "2.0"]
    area = " 10" if ext == "rch" else ".11499E+03"
    path.write_text("\n" * 9 + "".join(f"{prefix}{period:>4}{area} {i} 99\n"
                                         for i, period in enumerate(periods, 1)))
    name = "flow_out_cms" if ext == "rch" else "et_mm"
    values = read_output_file(path, [name], [[1]], simulation_time={"time_step_code": code})
    assert values[0].tolist() == ([1, 2] if code == 0 else [1])
    assert read_output_file(path, [name], [[1]])[0].equals(values[0])


def test_watout(tmp_path):
    path = tmp_path / "watout.dat"
    path.write_text("\n" * 6 + "2000 1 0 8.5 12" + " 0" * 17 + "\n")
    day = date(2000, 1, 1)
    assert read_watout_file(path, ["flow_cms"], day, day)[0].tolist() == [8.5]


def test_search_add_and_persist_names(tmp_path):
    from streamlit.testing.v1 import AppTest

    for i in [1, 2]:
        (tmp_path / f"{i:05}0000.sub").touch()
    app = AppTest.from_string("""
import streamlit as st
from SWATTools.gui.calibration_view import render_calibration_outputs
render_calibration_outputs()
""", default_timeout=45)
    app.session_state["calibration_txtinout_folder"] = str(tmp_path)
    app.run()
    assert not app.exception
    matches = [label for label in app.selectbox[0].options if "actual evapotranspiration" in label]
    assert len(matches) == 2
    choice = next(x for x in app.selectbox[0].options if x.startswith("wyld_mm ") and x.endswith(".sub"))
    app.selectbox[0].select(choice).run()
    app.multiselect[0].set_value([1, 2]).run()
    app.button(key="calibration_add_output").click().run()
    assert not app.exception
    table = app.session_state["calibration_outputs"]
    assert table.iloc[-1].tolist() == ["output.sub", "wyld_mm", "1,2"]
    assert app.button(key="calibration_add_output").disabled
    assert not table.column_name.str.isdecimal().any()
    assert app.dataframe[0].value.location.tolist()[-2:] == ["subbasin 1", "subbasin 2"]
