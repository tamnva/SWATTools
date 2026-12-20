"""Post-delineation controls for the existing Model setup map."""
from __future__ import annotations

from pathlib import Path
from uuid import uuid4

import streamlit as st

from SWATTools.gui.app_support import start_background_job
from SWATTools.gui.map_view import attribute_rows
from SWATTools.model_setup.delineate import delineate, merged_outlets, split_point


def handle_basin_action(action: dict, mode: str, folder: Path, request: tuple, busy: bool,
                        network: Path | None = None) -> None:
    """Consume each map command once and validate it against the current GIS revision."""
    state = st.session_state
    revision = state["basin_revision"]
    if (busy or action.get("revision") != revision or action.get("mode") != mode
            or action.get("id") == state.get("last_basin_action")):
        return
    state["last_basin_action"] = action["id"]
    summary = state["delineation_summary"]
    outlets = summary["subbasin_outlets"]
    try:
        if mode == "Merge":
            ids = action.get("ids", [])
            if not isinstance(ids, list) or not all(type(i) is int for i in ids):
                raise ValueError("Invalid subbasin selection.")
            links = {r["Subbasin"]: r["SubbasinR"] for r in attribute_rows(folder / "riv1.shp")}
            proposed = merged_outlets(outlets, links, ids, receiving_cells=summary.get("receiving_cells"))
        elif mode == "Split":
            if action.get("clear"):
                state.pop("basin_split_click", None)
                st.rerun()
                return
            candidate = state.get("basin_split_click")
            if not candidate or candidate[0] != revision:
                return
            _, point = split_point(folder, *candidate[1:], outlets, network=network)
            proposed = [*outlets, point]
        else:
            return
    except ValueError as error:
        st.warning(str(error))
        return
    _submit(mode, proposed, request)


def _submit(mode: str, proposed: list, request: tuple) -> None:
    dem, lon, lat, area, radius, root = request
    destination = Path(root) / "gis_edits" / uuid4().hex[:12]
    start_background_job(
        "Merge subbasins" if mode == "Merge" else "Split subbasin",
        "delineate", delineate, Path(dem), lon, lat, destination, area, radius,
        function_kwargs={"subbasin_outlets": tuple(proposed)},
        destination=destination, dem_text=st.session_state["result_dem"], lat=lat, lon=lon,
        request=request, edited=True,
    )
    st.rerun()


def basin_editor(folder: Path, request: tuple, busy: bool, *,
                 network: Path | None = None) -> tuple[str, tuple[int, ...], tuple | None]:
    """Preview edits and publish fresh GIS layers only after a successful job."""
    state = st.session_state
    revision = state["basin_revision"]
    if state.get("basin_history") and st.button("Undo last basin edit", disabled=busy,
                                               key=f"undo_{revision}"):
        state.update(state["basin_history"].pop())
        state.update(basin_revision=uuid4().hex, basin_split_click=None,
                     step_notice="Previous subbasin boundaries restored.")
        st.rerun()
    outlets = state["delineation_summary"]["subbasin_outlets"]
    mode = st.segmented_control(
        "Edit subbasins", ["View", "Merge", "Split"], default="View",
        key=f"basin_mode_{revision}", disabled=busy,
    ) or "View"
    selected = ()
    marker = None
    proposed = None
    if mode != "Split":
        state.pop("basin_split_click", None)
    if mode == "View":
        return mode, selected, marker
    st.caption("Edits can change basin IDs. Recreate HRUs and reassign reservoirs and management afterwards. "
               "Previously generated models stay unchanged.")
    if mode == "Merge":
        st.caption("Click subbasins to select or deselect them. Right-click for actions or use the map buttons. "
                   "Choose connected basins or tributaries meeting at one confluence. The longest river is retained.")
        return mode, selected, marker
    else:
        st.caption("Click a blue river, check the orange marker, then right-click or use Split subbasin.")
        if candidate := state.get("basin_split_click"):
            if candidate[0] == revision:
                try:
                    number, point = split_point(folder, *candidate[1:], outlets, network=network)
                    selected = (number,)
                    marker = point[::-1]
                    proposed = [*outlets, point]
                    st.caption(f"Split subbasin {number} at {marker[0]:.6f}°, {marker[1]:.6f}°.")
                except ValueError as error:
                    st.warning(str(error))
    apply = st.button("Split subbasin", key=f"apply_{mode}_{revision}", type="primary", disabled=busy or not proposed)
    if apply and proposed and not busy:
        _submit(mode, proposed, request)
    return mode, selected, marker
