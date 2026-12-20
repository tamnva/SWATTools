"""Reservoir and land management scenarios for prepared SWAT2012 projects."""
from __future__ import annotations

from difflib import unified_diff
from itertools import islice
import os
from pathlib import Path, PurePosixPath, PureWindowsPath
import shutil
import tempfile
from zipfile import BadZipFile, ZipFile

import streamlit as st

from SWATTools.gui.app_support import session_zip, workflow_sidebar_step
from SWATTools.gui.management_guide import guide
from SWATTools.gui.management_view import scenario_management
from SWATTools.gui.reservoir_view import reservoir_fields
from SWATTools.gui.workflow import choose_path, is_hosted_streamlit
from SWATTools.model_setup.management_project import plan_edits
from SWATTools.model_setup.management_update import update_management
from SWATTools.model_setup.reservoir import Reservoir
from SWATTools.model_setup.reservoir_scenario import Project, create_scenario, read_project
from SWATTools.model_setup.swat2012_writer import swat_name


def _unpack(archive: ZipFile, folder: Path) -> None:
    """Keep the entire TxtInOut subtree, excluding any surrounding session files."""
    entries = [item for item in archive.infolist() if not item.is_dir()]
    roots = [PurePosixPath(item.filename).parent for item in entries
             if PurePosixPath(item.filename).name.lower() == "file.cio"]
    if len(roots) != 1:
        raise ValueError("The ZIP must contain exactly one file.cio.")
    seen = set()
    size = 0
    for item in entries:
        path = PurePosixPath(item.filename)
        if not path.is_relative_to(roots[0]):
            continue
        relative = path.relative_to(roots[0])
        if (path.is_absolute() or not relative.parts or
                any(part.endswith((" ", ".")) or "\\" in part or ":" in part or
                    PureWindowsPath(part).is_reserved() for part in path.parts) or
                str(relative).casefold() in seen):
            raise ValueError("Unsafe or duplicate filename in the ZIP.")
        seen.add(str(relative).casefold())
        size += item.file_size
        if size > 1024**3:
            raise ValueError("The uncompressed TxtInOut exceeds 1 GiB. Use a local folder.")
        destination = folder.joinpath(*relative.parts)
        destination.parent.mkdir(parents=True, exist_ok=True)
        with archive.open(item) as source, destination.open("xb") as target:
            shutil.copyfileobj(source, target)


def _source(disabled: bool) -> tuple[Path | None, bool]:
    state = st.session_state
    local = os.name == "nt" or not is_hosted_streamlit()
    options = ["Calibration run"] + (["TxtInOut folder"] if local else []) + ["ZIP file"]
    mode = st.selectbox("Project source", options, key="scenario_source", disabled=disabled)
    if mode == "Calibration run":
        run = state.get("calibration_manual_model_dir") if state.get("calibration_manual_result") else None
        if run and (Path(run) / "file.cio").is_file():
            st.caption("Using the latest completed manual run from Calibration.")
            st.code(str(run), language=None)
            return Path(run), not local
        st.info("Complete a manual run in Calibration, or choose another project source.")
        return None, not local
    if mode == "TxtInOut folder":
        if st.button("Select TxtInOut folder", key="scenario_browse", disabled=disabled):
            selected = choose_path(True, target_key="scenario_folder")
            if selected:
                state["scenario_folder"] = selected
        value = st.text_input("TxtInOut folder", key="scenario_folder", disabled=disabled,
                              help="Enter the path to the folder that contains file.cio.")
        return (Path(value.strip()).expanduser() if value.strip() else None), False
    upload = st.file_uploader("Upload TxtInOut ZIP", type=["zip"], key="scenario_zip", disabled=disabled)
    if upload is None:
        return None, True
    if state.get("_scenario_upload_id") != upload.file_id:
        temp = tempfile.TemporaryDirectory(prefix="swat-input-")
        with ZipFile(upload) as archive:
            _unpack(archive, Path(temp.name))
        state["_scenario_temp"] = temp
        state["_scenario_upload_id"] = upload.file_id
    return Path(state["_scenario_temp"].name), True


def _reservoir_label(project: Project, number: int) -> str:
    reach = project.upstream_reach(number)
    location = f"reach {reach}" if reach else f"inflow node {project.reservoirs[number].inflow}"
    return f"Reservoir {number} · {location} · {project.files[number].name}"


SCENARIO_STEPS = ("Select existing project", "Choose scenario type", "Configure scenario")


def render_scenario(disabled: bool) -> None:
    """Export a new scenario or update only reviewed management inputs."""
    source = workflow_sidebar_step("scenario", 1, SCENARIO_STEPS[0], expanded=True)
    scenario_type = workflow_sidebar_step("scenario", 2, SCENARIO_STEPS[1], expanded=True)
    mode = scenario_type.radio("Scenario type", ["Reservoirs", "Management", "Management guide"],
                               key="scenario_type", disabled=disabled)
    change_section = workflow_sidebar_step("scenario", 3, SCENARIO_STEPS[2], expanded=True)
    # Keep the source widgets mounted while consulting the reference, including ZIP uploads.
    if mode == "Management guide":
        with source:
            try:
                _source(disabled)
            except (OSError, ValueError, BadZipFile, RuntimeError) as error:
                st.error(str(error))
        change_section.caption("Use the management guide in the main panel.")
        guide("scenario_guide")
        return
    st.subheader("Reservoir scenario" if mode == "Reservoirs" else "Management")
    if mode == "Reservoirs":
        st.caption("Create a separate SWAT2012 project. The original TxtInOut and calibrated parameters stay unchanged.")
    else:
        st.caption("Start from existing HRU or water inputs. Assign edits, review the changed files, then save. "
                   "Other inputs and calibration values stay unchanged.")
    try:
        with source:
            folder, download = _source(disabled)
        if folder is None:
            st.info("Select a SWAT project in step 1 to continue.")
            return
        project = read_project(folder)
    except (OSError, ValueError, BadZipFile, RuntimeError) as error:
        st.error(f"Cannot load TxtInOut: {error}")
        return

    st.caption(f"{project.figure.name} · Start year {project.year} · {len(project.reaches)} reaches · "
               f"{len(project.reservoirs)} reservoirs")
    if mode == "Management":
        change_section.caption("Assign, review, and save management changes in the main panel.")
        saved = st.session_state.pop("_management_saved", None)
        if saved and saved[0] == project.folder:
            st.success(f"Updated {saved[1]} file(s) in {project.folder}. Backup: {saved[2]}")
            st.info("Rerun SWAT before using existing results.")
        try:
            plans = scenario_management(project, disabled)
            if plans:
                _save_management(project, plans, download, disabled,
                                 copy_only=st.session_state["scenario_source"] == "Calibration run")
        except (ValueError, OSError) as error:
            st.error(f"Cannot prepare management inputs: {error}")
            return
        return

    key = f"scenario_{project.folder}"
    with change_section:
        action = st.radio("Action", ["Add reservoir", "Remove reservoir"], key=f"{key}_action",
                          disabled=disabled)
        adding = action == "Add reservoir"
        if adding:
            reaches = project.available_reaches()
            if not reaches:
                st.info("All reach outlets already have reservoirs.")
                return
            reach = st.selectbox("Reach outlet", reaches, key=f"{key}_reach", disabled=disabled)
        else:
            if not project.reservoirs:
                st.info("No reservoirs are routed in this project.")
                return
            number = st.selectbox("Reservoir to remove", sorted(project.reservoirs),
                                  format_func=lambda n: _reservoir_label(project, n),
                                  key=f"{key}_remove", disabled=disabled)
    change: Reservoir | int | None
    if adding:
        name = swat_name(reach) + ".res"
        st.markdown(f"**Add reservoir at the outlet of reach {reach}**")
        st.caption(f"Uncontrolled spillway (IRESCO = 0), active from the start of {project.year}. "
                   f"Creates {name} and updates routing in {project.figure.name}.")
        values = reservoir_fields(key, reach, disabled, two_columns=True)
        try:
            change = Reservoir(reach, **values)
        except ValueError as error:
            st.info(str(error))
            change = None
        suffix = f"add_reach_{reach}"
    else:
        change = number
        st.write("Remove:", _reservoir_label(project, number))
        cmd = project.reservoirs[number]
        st.caption(f"Bypass reservoir {number} in {project.figure.name}: downstream commands will "
                   f"use hydrograph {cmd.inflow} instead of {cmd.node}. Shared files are retained.")
        last = len(project.reservoirs)
        if number != last:
            st.warning(f"SWAT requires consecutive IDs. Reservoir {last} will become {number}. "
                       "Use the new ID when selecting outputs.")
        suffix = f"remove_reservoir_{number}"

    _export(project, download, disabled, change, suffix)


def _save_management(project: Project, plans: tuple, download: bool, disabled: bool, *,
                     copy_only: bool = False) -> None:
    st.divider()
    st.markdown("#### Review and save")
    edits = plan_edits(project, plans)
    if not edits:
        st.info("The assignments match the existing inputs. No files need updating.")
        return
    st.caption(f"{len(edits)} changed file(s). Only assigned changes are included, not drafts.")
    st.dataframe([{"File": e.path.name, "Action": "Update" if e.before is not None else "Create"}
                  for e in edits], hide_index=True, width="stretch")
    with st.expander("Compare changed lines"):
        selected = st.selectbox("Input file", range(len(edits)), format_func=lambda i: edits[i].path.name,
                                key="_management_compare")
        edit = edits[selected]
        before = (edit.before or b"").decode("latin1").splitlines()
        after = edit.after.decode("latin1").splitlines()
        diff = unified_diff(before, after, "Current", "Proposed", n=1, lineterm="")
        st.code("\n".join(islice(diff, 200)), language="diff")
        if next(diff, None) is not None:
            st.caption("Showing the first 200 lines of changes.")
    if download or copy_only:
        st.caption("Save a separate scenario. The source project stays unchanged.")
        _export(project, download, disabled, plans, "management")
        return
    method = st.radio("Save to", ["Update existing TxtInOut", "Create a scenario copy"],
                      horizontal=True, key="_management_destination")
    if method == "Create a scenario copy":
        _export(project, False, disabled, plans, "management")
        return
    st.write("Target folder:", str(project.folder))
    st.caption("A backup of affected inputs is created next to this folder. Close other writers before saving. "
               "Existing results will not be recalculated.")
    if st.button("Update TxtInOut", type="primary", key=f"_update_management_{hash(tuple(edits))}",
                 disabled=disabled):
        backup = update_management(project, plans, edits)
        st.session_state["_management_saved"] = (project.folder, len(edits), backup)
        st.session_state.pop("_scenario_result", None)
        st.rerun()


def _export(project: Project, download: bool, disabled: bool, change, suffix: str) -> None:
    key = f"scenario_{project.folder}"
    destination = project.folder.parent / f"{project.folder.name}_{suffix}"
    if not download:
        path = st.text_input("New scenario folder", value=str(destination),
                             key=f"{key}_{suffix}_destination", disabled=disabled)
        destination = Path(path.strip()).expanduser()
    st.caption("This creates inputs only. Rerun SWAT before using any copied results.")
    request = (project.folder, project.lines, project.year, change, destination, download)
    if st.button("Create scenario", type="primary", key="scenario_create",
                 disabled=disabled or change is None) and change is not None:
        st.session_state.pop("_scenario_result", None)
        try:
            with st.spinner("Creating scenario copy…"):
                if download:
                    with tempfile.TemporaryDirectory() as tmp:
                        target = create_scenario(project, Path(tmp) / "TxtInOut", change)
                        data = session_zip({"TxtInOut": target})
                else:
                    create_scenario(project, destination, change)
                    data = None
            st.session_state["_scenario_result"] = (request, data)
        except (OSError, ValueError) as error:
            st.error(f"Could not create scenario: {error}")
    result = st.session_state.get("_scenario_result")
    if result and result[0] == request and (download or destination.is_dir()):
        if download:
            st.success("Scenario ready. The original project is unchanged.")
            st.download_button("Download scenario ZIP", result[1], file_name=f"TxtInOut_{suffix}.zip",
                               mime="application/zip", key="scenario_download")
        else:
            st.success(f"Scenario saved to {destination.resolve()}")
