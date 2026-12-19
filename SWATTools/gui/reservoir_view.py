"""Model setup controls for reservoirs attached to delineated reaches."""
from __future__ import annotations

from pathlib import Path

import streamlit as st

from SWATTools.gui.map_view import attribute_rows
from SWATTools.model_setup.reservoir import Reservoir


@st.cache_data(show_spinner=False, max_entries=8)
def _reach_ids(path: Path, revision: int) -> list[int]:
    return sorted({int(row["Subbasin"]) for row in attribute_rows(path)})


def reservoir_controls(path: Path, defaults: tuple[Reservoir, ...],
                       disabled: bool) -> tuple[Reservoir, ...] | None:
    """Return configured reservoirs, or None while a configuration is invalid."""
    ids = _reach_ids(path, path.with_suffix(".dbf").stat().st_mtime_ns)
    saved = {reservoir.reach: reservoir for reservoir in defaults}
    key = f"setup_reservoir_{path}"
    with st.expander("Reservoirs"):
        reaches = st.multiselect("Reaches with reservoirs", ids,
                                 default=[reach for reach in ids if reach in saved],
                                 key=key, disabled=disabled)
        if not reaches:
            return ()
        st.caption("Reservoirs are placed at the downstream end of each selected reach. "
                   "SWAT simulates uncontrolled spillway releases (IRESCO = 0).")
        reservoirs = []
        valid = True
        for reach in sorted(reaches):
            st.markdown(f"**Reach {reach}**")
            values = reservoir_fields(key, reach, disabled, saved.get(reach))
            try:
                reservoirs.append(Reservoir(reach, **values))
            except ValueError as error:
                st.warning(str(error))
                valid = False
        return tuple(reservoirs) if valid else None


def reservoir_fields(key: str, reach: int, disabled: bool, default: Reservoir | None = None,
                     *, two_columns: bool = False) -> dict[str, float]:
    """Share physical units and widget keys between setup and scenario editing."""
    fields = (
        ("principal_area_ha", "Principal spillway area (ha)"),
        ("principal_volume_m3", "Principal spillway storage (m³)"),
        ("emergency_area_ha", "Emergency spillway area (ha)"),
        ("emergency_volume_m3", "Emergency spillway storage (m³)"),
        ("initial_volume_m3", "Initial storage (m³)"),
        ("release_m3_s", "Mean principal spillway release (m³/s)"),
        ("seepage_mm_h", "Bottom hydraulic conductivity (mm/h)"),
    )
    columns = st.columns(2) if two_columns else [st.container()]
    return {
        field: columns[i % len(columns)].number_input(
            label, min_value=0.0, value=float(getattr(default, field, 0)),
            format="%.8g", key=f"{key}_{reach}_{field}", disabled=disabled,
        )
        for i, (field, label) in enumerate(fields)
    }
