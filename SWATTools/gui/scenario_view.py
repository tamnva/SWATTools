"""Reservoir scenarios for prepared SWAT2012 projects."""
from __future__ import annotations

import os
from pathlib import Path, PurePosixPath, PureWindowsPath
import shutil
import tempfile
from zipfile import BadZipFile, ZipFile

import streamlit as st

from SWATTools.gui.app_support import session_zip
from SWATTools.gui.reservoir_view import reservoir_fields
from SWATTools.gui.workflow import choose_path, is_hosted_streamlit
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
    model = state.get("model_folder")
    local = os.name == "nt" or not is_hosted_streamlit()
    options = (["Folder"] if local else []) + (["Model setup"] if model else []) + ["ZIP file"]
    mode = st.selectbox("Project source", options, key="scenario_source", disabled=disabled)
    if mode == "Folder":
        default = str(state.get("calibration_txtinout_folder") or "")
        if st.button("Select TxtInOut folder", key="scenario_browse", disabled=disabled):
            selected = choose_path(True, target_key="scenario_folder")
            if selected:
                state["scenario_folder"] = selected
        state.setdefault("scenario_folder", default if (Path(default) / "file.cio").exists() else "")
        value = st.text_input("TxtInOut folder", key="scenario_folder", disabled=disabled)
        return (Path(value.strip()) if value.strip() else None), False
    if mode == "Model setup":
        return Path(model), not local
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


def render_scenario(disabled: bool) -> None:
    """Preview and export one reservoir change without touching the baseline."""
    st.subheader("Reservoir scenario")
    st.caption("Create a separate SWAT2012 project. The original TxtInOut and calibrated parameters stay unchanged.")
    try:
        with st.sidebar.expander("1. Existing project", expanded=True):
            folder, download = _source(disabled)
        if folder is None:
            st.info("Choose an existing TxtInOut folder or upload a ZIP containing file.cio and the SWAT inputs.")
            return
        project = read_project(folder)
    except (OSError, ValueError, BadZipFile, RuntimeError) as error:
        st.error(f"Cannot load TxtInOut: {error}")
        return

    st.caption(f"{project.figure.name} · Start year {project.year} · {len(project.reaches)} reaches · "
               f"{len(project.reservoirs)} reservoirs")
    key = f"scenario_{project.folder}"
    with st.sidebar.expander("2. Reservoir change", expanded=True):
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
