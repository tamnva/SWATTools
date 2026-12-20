"""Streamlit application for interactive SWAT watershed setup."""
from __future__ import annotations

from datetime import date
import shutil
import tempfile
from dataclasses import replace
from inspect import signature as inspect_signature
from pathlib import Path
from uuid import uuid4

import folium
from folium.plugins import Draw
import numpy as np
import rasterio
import streamlit as st
from pyproj import Geod, Transformer
from shapely.geometry import shape
from streamlit_folium import st_folium
from SWATTools.gui.about_view import render_about
from SWATTools.gui.basin_editor import basin_editor, handle_basin_action
from SWATTools.gui.management_view import setup_management, setup_guide
from SWATTools.gui.scenario_view import SCENARIO_STEPS, render_scenario
from SWATTools.gui.visualization_view import VISUALIZATION_STEPS, render_visualization

from SWATTools.gui.map_view import (BasinMapActions, attribute_rows, category_legend,
    add_map_notice, add_outlet_picker, compact_map_controls, dem_bounds, dem_overlay, make_map)
from SWATTools.gui.calibration_view import (CALIBRATION_STEPS, initialize_calibration_defaults,
    render_calibration_sidebar, render_calibration_content)
from SWATTools.gui.config_persistence import gui_config_path, save_gui_config
from SWATTools.gui.workflow import (choose_path, dem_dataset_path, is_hosted_streamlit,
    compute_drainage_preview, extract_area, reset_area)
from SWATTools.model_setup.delineate import delineate
from SWATTools.model_setup.hru_overlay import create_hru_overlay
from SWATTools.model_setup.main import PACKAGE_CONFIG
from SWATTools.model_setup.namelist import PATH_FIELDS, load_config
from SWATTools.model_setup.reference_editor import reference_editor

from SWATTools.gui.app_support import (
    DATA, DEM_LANDUSE_SOIL, STREAMLIT_AOI_LIMIT_KM2, RectangleAreaOverlay,
    background_job_running, centered_alert, clear_generated_outputs, get_step_notice,
    model_generation_root, model_number_input, render_background_job, save_default_data_setting,
    select_stage, start_background_job, model_setup_session_zip,
    write_swat_input_job,
)

def main() -> None:
    st.set_page_config(page_title="Soil and Water Assessment Tools - Germany", layout="wide")
    pending_path = st.session_state.pop("_pending_path_selection", None)
    if pending_path:
        target_key, selected_path, *selection_state = pending_path
        st.session_state[target_key] = selected_path
        if selection_state:
            st.session_state[selection_state[0]] = True
    requested_stage = st.query_params.get("stage")
    # Redirect retired stage links to setup instead of displaying a removed page.
    if requested_stage == "validation":
        requested_stage = "model"
    st.session_state.setdefault(
        "about_panel_open", requested_stage not in
        {"model", "calibration", "scenario", "visualization"},
    )
    st.session_state.setdefault(
        "active_stage", requested_stage if requested_stage in
        {"model", "calibration", "scenario", "visualization"} else "model",
    )
    # Existing browser sessions may still hold the retired stage across a rerun.
    if st.session_state["active_stage"] == "validation":
        st.session_state["active_stage"] = "model"
    active_stage = st.session_state["active_stage"]
    if active_stage != "scenario" or st.session_state["about_panel_open"]:
        for key in list(st.session_state):
            if key.startswith("scenario_") and key not in {
                "scenario_zip", "scenario_browse", "scenario_create", "scenario_download",
            }:
                st.session_state[key] = st.session_state[key]
    step_notice = get_step_notice()
    css = Path(__file__).with_name("styles.css").read_text(encoding="utf-8")
    st.markdown(f"<style>{css}</style>", unsafe_allow_html=True)
    with st.container(key="stage_header"):
        st.markdown('<header class="terrain-header"><h1>Soil and Water Assessment Tools - DE</h1></header>',
                    unsafe_allow_html=True)
        model, arrow_one, calibration, arrow_two, scenario, arrow_three, visualization, about = st.columns(
            8, gap="small", vertical_alignment="center",
        )
        arrow_one.markdown("&#8594;", unsafe_allow_html=True)
        arrow_two.markdown("&#8594;", unsafe_allow_html=True)
        arrow_three.markdown("&#8594;", unsafe_allow_html=True)
        model_help = "\n".join((
            "1. Select your study area",
            "2. Create river network",
            "3. Select outlet and delineate basin",
            "4. Create HRUs",
            "5. Management (optional)",
            "6. Write SWAT input",
        ))
        calibration_help = "\n".join(CALIBRATION_STEPS)
        scenario_help = "\n".join(f"{number}. {label}" for number, label in enumerate(SCENARIO_STEPS, 1))
        visualization_help = "\n".join(
            f"{number}. {label}" for number, label in enumerate(VISUALIZATION_STEPS, 1)
        )

        for column, stage, label, help_text in (
            (model, "model", "1. Model setup", model_help),
            (calibration, "calibration", "2. Calibration", calibration_help),
            (scenario, "scenario", "3. Scenario simulation", scenario_help),
            (visualization, "visualization", "4. Visualization", visualization_help),
        ):
            column.button(label, key=f"navigate_{stage}",
                          help=help_text,
                          type="primary" if stage == active_stage and not st.session_state["about_panel_open"] else "secondary",
                          on_click=select_stage, args=(stage,))
        about.button(
            "About this app",
            key="about_button",
            type="primary" if st.session_state["about_panel_open"] else "secondary",
            help="Learn about SWATTools and the current app workflow.",
            on_click=select_stage, args=("about",),
        )
    # Keep run settings when the calibration panel is hidden by workflow navigation.
    for key in ("calibration_run_mode", "calibration_auto_source", "calibration_auto_count",
                "calibration_auto_seed", "calibration_auto_workers"):
        if key in st.session_state:
            st.session_state[key] = st.session_state[key]
    if job_error := st.session_state.pop("background_job_error", None):
        centered_alert(job_error)
    render_background_job()
    if st.session_state.get("about_panel_open"):
        # Preserve settings owned by widgets while the About view hides them.
        for key in (
            "dem_source", "show_reference", "hyras_start_year", "hyras_end_year",
            "calibration_run_mode", "calibration_plot_variable",
            "calibration_observed_preview_file", "calibration_add_parameter",
        ):
            if key in st.session_state:
                st.session_state[key] = st.session_state[key]
        with st.container(key="about_panel"):
            render_about()
            if st.button("Back to workflow", key="close_about", type="primary"):
                st.session_state["about_panel_open"] = False
                st.rerun()
        return
    st.session_state.setdefault("dem_path", str(DEM_LANDUSE_SOIL / "dem.tif"))
    st.session_state.setdefault("dem_source", "Europe DEM")
    st.session_state.setdefault("user_dem_path", "")
    st.session_state.setdefault("model_inputs", None)
    st.session_state.setdefault("use_default_data", True)
    st.session_state.setdefault("landuse_path", str(DEM_LANDUSE_SOIL / "landuse.tif"))
    st.session_state.setdefault("soil_path", str(DEM_LANDUSE_SOIL / "soil.tif"))
    st.session_state.setdefault("landuse_lookup", str(DEM_LANDUSE_SOIL / "user_landuse_lookup.csv"))
    st.session_state.setdefault("soil_lookup", str(DEM_LANDUSE_SOIL / "user_soil_lookup.csv"))
    st.session_state.setdefault("qswat_database", str(DATA / "default_data" / "QSWATRef2012.sqlite"))
    st.session_state.setdefault("area_km2", 5.0)
    st.session_state.setdefault("snap_m", 2000.0)
    st.session_state.setdefault("slope_percent", 10.0)
    current_year = date.today().year
    st.session_state.setdefault("hyras_start_year", current_year - 2)
    st.session_state.setdefault("hyras_end_year", current_year)
    if "output_path" not in st.session_state:
        random_output = Path(tempfile.gettempdir()) / f"swat-delineation-{uuid4().hex[:8]}"
        st.session_state["output_path"] = str(random_output)
        st.session_state["default_output_path"] = st.session_state["output_path"]
    output_root = Path(st.session_state["output_path"]).expanduser().resolve()
    output_root.mkdir(parents=True, exist_ok=True)
    st.session_state["output_path"] = str(output_root)
    st.session_state.setdefault("outlet", None)
    st.session_state.setdefault("result_folder", None)
    st.session_state.setdefault("hru_folder", None)
    st.session_state.setdefault("result_dem", None)
    st.session_state.setdefault("model_folder", None)
    st.session_state.setdefault("model_request", None)
    st.session_state.setdefault("run_result", None)
    st.session_state.setdefault("drainage_preview", None)
    st.session_state.setdefault("drainage_preview_request", None)
    initialize_calibration_defaults(output_root, st.session_state.get("model_folder"))
    job_running = background_job_running()
    workflow_done = (
        bool(st.session_state.get("active_dem")),
        bool(st.session_state.get("drainage_preview")),
        bool(st.session_state.get("result_folder")),
        bool(st.session_state.get("hru_folder") and st.session_state.get("overlay_summary")),
        bool(st.session_state.get("model_folder")),
    )
    active_workflow_step = next(
        (index + 1 for index, done in enumerate(workflow_done) if not done),
        None,
    )
    previous_result = st.session_state["result_folder"]
    if previous_result and not ((previous_result / "subs1.shp").exists() and
                                (previous_result / "riv1.shp").exists()):
        st.session_state["result_folder"] = None

    left = st.sidebar
    right = st.container()
    workflow_heading = {
        "model": "Model setup workflow",
        "calibration": "Calibration workflow",
        "scenario": "Scenario simulation workflow",
        "visualization": "Visualization workflow",
    }[st.session_state["active_stage"]]
    with left:
        st.header(workflow_heading)
        st.caption({
            "model": "Follow the numbered steps to build a SWAT input folder. Keep default data on to use the supplied maps.",
            "calibration": "For a first run, select your model, check the outputs and choose Manual in step 5. Add observations to assess the fit.",
            "scenario": "Choose an existing model and a change to test. Use a separate copy to keep the original for comparison.",
            "visualization": "Choose Spatial for a map or Temporal for a time series, then select the data and variable to display.",
        }[active_stage])
    if st.session_state["active_stage"] != "model":
        # Detach hidden widgets from Streamlit's stale-widget cleanup.
        for key in ("dem_source", "show_reference"):
            if key in st.session_state:
                st.session_state[key] = st.session_state[key]
        with left:
            if st.session_state["active_stage"] == "calibration":
                render_calibration_sidebar(left)
        with right:
            if st.session_state["active_stage"] == "calibration":
                render_calibration_content()
            elif active_stage == "visualization":
                render_visualization()
            else:
                render_scenario(job_running)
        return

    st.session_state["_use_default_data_widget"] = st.session_state["use_default_data"]
    use_default_data = left.toggle(
        "Use default data", key="_use_default_data_widget",
        on_change=save_default_data_setting,
    )
    with left.container(key=f"workflow_stage_1_{'done' if workflow_done[0] else 'active' if active_workflow_step == 1 else 'inactive'}"):
        study_area_section = st.expander(
            "1. Select your study area", expanded=active_workflow_step == 1,
        )
    dem_source = (study_area_section.selectbox(
        "DEM source", ("Europe DEM", "User DEM"), key="dem_source",
        help="Use the packaged Europe DEM or choose a DEM supplied for this project.",
    ) if not use_default_data else "Europe DEM")
    if not use_default_data and dem_source == "User DEM":
        if study_area_section.button(
            "Select User DEM", key="select_user_dem_button",
            type="primary",
            help=st.session_state["user_dem_path"] or "Choose a DEM GeoTIFF or Arc/Info GRID raster",
        ):
            selected = choose_path(directory=False, raster_name="User DEM", target_key="user_dem_path")
            if selected:
                st.session_state["user_dem_path"] = str(dem_dataset_path(Path(selected)))
                st.rerun()
        user_dem_name = Path(st.session_state["user_dem_path"]).name
        study_area_section.caption(f"File name: {user_dem_name or '(not selected)'}")
        dem_text = st.session_state["user_dem_path"]
    else:
        dem_text = st.session_state["dem_path"]
    if not use_default_data and study_area_section.button(
        "Browse output folder", key="select_output_folder_button", type="primary",
        help=st.session_state["output_path"],
    ):
        selected = choose_path(directory=True, target_key="output_path")
        if selected:
            selected_root = Path(selected).expanduser().resolve()
            selected_root.mkdir(parents=True, exist_ok=True)
            st.session_state["output_path"] = str(selected_root)
            st.rerun()
    output_text = st.session_state["output_path"]
    study_area_controls = study_area_section.container()
    model_inputs = st.session_state["model_inputs"]
    with left.container(key=f"workflow_stage_2_{'done' if workflow_done[1] else 'active' if active_workflow_step == 2 else 'inactive'}"):
        river_section = st.expander("2. Create river network", expanded=active_workflow_step == 2)
    with river_section:
        area = (float(st.session_state["area_km2"]) if use_default_data else model_number_input(
            "Stream threshold / subbasin area (km²)",
            "area_km2", min_value=0.001, step=0.1,
            help="Smaller thresholds generally create more subbasins; not an exact target size.",
        ))
        network_requested = st.button(
            "Create river network", type="primary", width="stretch",
            disabled=st.session_state.get("active_dem") is None or job_running,
            key="create_network_button",
        )
    with left.container(key=f"workflow_stage_3_{'done' if workflow_done[2] else 'active' if active_workflow_step == 3 else 'inactive'}"):
        # Older supported Streamlit versions cannot report whether an expander is open.
        outlet_tracking = ({"key": "outlet_stage_open", "on_change": "rerun"}
                           if "on_change" in inspect_signature(st.expander).parameters else {})
        outlet_section = st.expander(
            "3. Select outlet and delineate basin", expanded=active_workflow_step == 3,
            **outlet_tracking,
        )
    with outlet_section:
        radius = (float(st.session_state["snap_m"]) if use_default_data else
                  model_number_input("Outlet snap radius (m)", "snap_m",
                                     min_value=0.0, step=100.0))
        st.caption("Confirmed outlets snap to the nearest visible channel cell.")
    with left.container(key=f"workflow_stage_4_{'done' if workflow_done[3] else 'active' if active_workflow_step == 4 else 'inactive'}"):
        hru_section = st.expander("4. Create HRUs", expanded=active_workflow_step == 4)
    with hru_section:
        if not use_default_data:
            if st.button("Select land use", type="primary", help=st.session_state["landuse_path"]):
                selected = choose_path(directory=False, raster_name="land-use", target_key="landuse_path")
                if selected:
                    st.session_state["landuse_path"] = str(dem_dataset_path(Path(selected)))
            landuse_name = Path(st.session_state["landuse_path"]).name
            st.caption(f"File name: {landuse_name or '(not selected)'}")
        landuse_text = st.session_state["landuse_path"]
        if not use_default_data:
            if st.button("Select soil", type="primary", help=st.session_state["soil_path"]):
                selected = choose_path(directory=False, raster_name="soil", target_key="soil_path")
                if selected:
                    st.session_state["soil_path"] = str(dem_dataset_path(Path(selected)))
            soil_name = Path(st.session_state["soil_path"]).name
            st.caption(f"File name: {soil_name or '(not selected)'}")
        soil_text = st.session_state["soil_path"]
        if Path(soil_text).expanduser().resolve() == (DEM_LANDUSE_SOIL / "soil.tif").resolve():
            st.caption("Soil map from BÜK1000 (BGR, Germany).")
        if not use_default_data:
            if st.button("Select land-use lookup CSV", type="primary", help=st.session_state["landuse_lookup"]):
                selected = choose_path(
                    directory=False, raster_name="land-use lookup CSV", target_key="landuse_lookup",
                    file_filter="CSV files (*.csv)|*.csv|All files (*.*)|*.*",
                )
                if selected:
                    st.session_state["landuse_lookup"] = selected
                    st.rerun()
            land_lookup_name = Path(st.session_state["landuse_lookup"]).name
            st.caption(f"File name: {land_lookup_name or '(not selected)'}")
        land_lookup = Path(st.session_state["landuse_lookup"]).expanduser()
        if not use_default_data:
            if st.button("Select soil lookup CSV", type="primary", help=st.session_state["soil_lookup"]):
                selected = choose_path(
                    directory=False, raster_name="soil lookup CSV", target_key="soil_lookup",
                    file_filter="CSV files (*.csv)|*.csv|All files (*.*)|*.*",
                )
                if selected:
                    st.session_state["soil_lookup"] = selected
                    st.rerun()
            soil_lookup_name = Path(st.session_state["soil_lookup"]).name
            st.caption(f"File name: {soil_lookup_name or '(not selected)'}")
        soil_lookup = Path(st.session_state["soil_lookup"]).expanduser()
        slope_threshold = (float(st.session_state["slope_percent"]) if use_default_data else
                           model_number_input("Slope-class by percentile (%)", "slope_percent",
                                              min_value=0.1, step=1.0,
                                              help="Class 1 is below this percentile; class 2 is at or above it."))
        st.caption("Each hydrologic response unit (HRU) groups land with the same land use, soil and slope class within a subbasin. All sizes are included.")
    # Reservoirs need delineated reaches; field operations also need the HRU overlay.
    input_stage = "done" if workflow_done[4] else "active" if active_workflow_step == 5 else "inactive"
    with left.container(key=f"workflow_stage_5_{input_stage}"):
        management_section = st.expander("5. Management (optional)", expanded=active_workflow_step == 5)
    with management_section:
        st.caption("Optional · Reservoirs, crop rotations, field operations, conservation practices and water management.")
        if st.button("Search management guide", key="setup_guide", width="stretch"):
            setup_guide()
        management_controls = st.empty()
        management_controls.button("Water management", key="management_not_ready", disabled=True,
                                   width="stretch", help="Delineate the basin in step 3 to select reservoir reaches.")
    with left.container(key=f"workflow_stage_6_{input_stage}"):
        swat_section = st.expander("6. Write SWAT input", expanded=active_workflow_step == 5)
    with swat_section:
        if not use_default_data and st.button("Select SWAT reference database", type="primary", help=st.session_state["qswat_database"],
                     key="browse_database_button"):
            selected = choose_path(
                directory=False, raster_name="SWAT reference database", target_key="qswat_database",
                file_filter="Database (*.sqlite;*.db;*.mdb)|*.sqlite;*.db;*.mdb|All files (*.*)|*.*",
            )
            if selected:
                st.session_state["qswat_database"] = selected
                st.rerun()
        if not use_default_data:
            database_name = Path(st.session_state["qswat_database"]).name
            st.caption(f"File name: {database_name or '(not selected)'}")
        database = Path(st.session_state["qswat_database"]).expanduser()
        show_reference = st.toggle("View / edit reference database", key="show_reference")
        get_hyras_data = True
        if use_default_data:
            hyras_start_year = int(st.session_state["hyras_start_year"])
            hyras_end_year = int(st.session_state["hyras_end_year"])
        else:
            st.markdown("Get HYRAS meteorological data")
            hyras_start_year = int(st.number_input(
                "Start year", min_value=1950, max_value=current_year,
                step=1, key="hyras_start_year",
            ))
            hyras_end_year = int(st.number_input(
                "End year", min_value=1950, max_value=current_year,
                step=1, key="hyras_end_year",
            ))
        if hyras_start_year > hyras_end_year:
            st.error("Start year must be less than or equal to End year.")
        st.caption("HYRAS data will be downloaded for the selected period when you create TxtInOut.")

    river_controls = river_section.container()
    outlet_controls = outlet_section.container()
    delineation_controls = outlet_section.container()
    basin_edit_controls = outlet_section.container()
    hru_controls = hru_section.container()
    swat_controls = swat_section.container()

    if show_reference:
        reference_editor(database, left, right)
        return
    st.session_state.pop("reference_page", None)
    if not output_text.strip():
        centered_alert("Enter an output folder path.")
        return
    output_root = Path(output_text)
    gis_root = output_root / "GIS"
    source_key = (dem_text.strip(), str(output_root))
    if st.session_state.get("area_source") != source_key:
        clear_generated_outputs()
        st.session_state["area_source"] = source_key
    active = st.session_state.get("active_dem")
    if not active or not active.is_file():
        start = model_inputs and [model_inputs.outlet_lat, model_inputs.outlet_lon]
        overview = folium.Map(location=start or [51, 10], zoom_start=11 if start else 5, control_scale=True)
        if dem_source == "User DEM" and dem_text.strip():
            try:
                user_bounds, _ = dem_bounds(dem_dataset_path(Path(dem_text).expanduser()))
                dem_extent = folium.FeatureGroup(name="DEM extent", overlay=True, show=True)
                folium.Rectangle(
                    bounds=user_bounds, color="#f59e0b", weight=3, fill=False,
                    tooltip="User DEM extent",
                ).add_to(dem_extent)
                dem_extent.add_to(overview)
                overview.fit_bounds(user_bounds)
            except Exception as error:
                centered_alert(f"Cannot read User DEM extent: {error}")
        compact_map_controls(overview)
        if step_notice:
            add_map_notice(overview, step_notice)
        seed = st.session_state.setdefault("study_map_seed", st.session_state.get("study_drawings", []))[-1:]
        drawn_items = folium.FeatureGroup(control=False).add_to(overview)
        area_labels = folium.FeatureGroup(control=False).add_to(overview)
        for drawing in seed:
            region = shape(drawing["geometry"])
            west, south, east, north = region.bounds
            area_km2 = abs(Geod(ellps="WGS84").geometry_area_perimeter(region)[0]) / 1_000_000
            area_warning = (
                '<span style="display:block;color:#b45309;font-size:11px;line-height:1.35;'
                'margin-top:5px;max-width:230px;white-space:normal">'
                'For Streamlit hosting, select less than 2,000 km<sup>2</sup> due to compute limits.</span>'
                if is_hosted_streamlit() and area_km2 > STREAMLIT_AOI_LIMIT_KM2 else ''
            )
            folium.Rectangle([[south, west], [north, east]]).add_to(drawn_items)
            folium.Marker(
                [(south + north) / 2, (west + east) / 2],
                icon=folium.DivIcon(class_name="swat-area-badge", html=(
                    '<div style="width:max-content;white-space:nowrap;transform:translate(-50%,-50%);'
                    'background:rgba(255,255,255,.96);border:1px solid rgba(0,158,122,.3);'
                    'border-radius:12px;padding:8px 12px;box-shadow:0 6px 20px rgba(0,0,0,.2);'
                    'font-family:system-ui,sans-serif;pointer-events:none">'
                    '<span style="display:block;color:#007d65;font-size:10px;font-weight:700;'
                    'letter-spacing:.08em">AREA OF INTEREST</span>'
                    f'<strong style="display:block;color:#173b35;font-size:17px;line-height:1.3">'
                    f'{area_km2:,.2f} km<sup>2</sup></strong>{area_warning}</div>'
                )),
            ).add_to(area_labels)
        RectangleAreaOverlay(drawn_items, area_labels, is_hosted_streamlit()).add_to(overview)
        Draw(feature_group=drawn_items,
             draw_options={k: False for k in ("polygon", "polyline", "circle", "marker", "circlemarker")},
             edit_options={"edit": False, "remove": True}).add_to(overview)
        folium.LayerControl(collapsed=False).add_to(overview)
        with right:
            event = st_folium(overview, width=None, height=740,
                          key=f"area_{source_key}",
                          returned_objects=["all_drawings"])
        if event and event.get("all_drawings") is not None:
            st.session_state["study_drawings"] = event["all_drawings"][-1:]
        drawings = st.session_state.get("study_drawings", [])
        with study_area_controls.container():
            st.caption(
                "Select a study area in Germany — the current version supports Germany only. "
                "Use the rectangle tool to include the entire upstream basin, then click Extract DEM to clip the elevation map."
            )
            if is_hosted_streamlit() and drawings:
                selected_area = abs(Geod(ellps="WGS84").geometry_area_perimeter(
                    shape(drawings[-1]["geometry"])
                )[0]) / 1_000_000
                if selected_area > STREAMLIT_AOI_LIMIT_KM2:
                    st.warning("For Streamlit hosting, select an area under 2,000 km² due to compute limits.")
            if study_area_controls.button(
                "Extract DEM", type="primary", disabled=not drawings or job_running,
            ):
                west, south, east, north = shape(drawings[-1]["geometry"]).bounds
                st.session_state["aoi_coordinates"] = {
                    "latitude_min_max": [south, north],
                    "longitude_min_max": [west, east],
                }
                start_background_job(
                    "Extracting DEM for the study area",
                    "extract_dem",
                    extract_area,
                    dem_dataset_path(Path(dem_text).expanduser()),
                    drawings[-1]["geometry"],
                    gis_root,
                )
                st.rerun()
        return
    with study_area_controls.container():
        st.caption("The DEM has been extracted. Choose Change study area to draw a new rectangle.")
        study_area_controls.button("Extract DEM", type="primary", disabled=True,
                                   key="extract_dem_complete")
        st.button("Change study area", type="primary", on_click=reset_area)
    dem_text = str(active)
    signature = (str(active), float(area))
    if st.session_state.get("network_signature") != signature:
        st.session_state.update(network_signature=signature, network_created=False, outlet=None,
                                last_map_click=None, result_folder=None, hru_folder=None,
                                model_folder=None, run_result=None, drainage_preview=None,
                                drainage_preview_request=None)
    if network_requested:
        st.session_state["network_created"] = True
        st.session_state["outlet"] = None
        st.session_state["last_map_click"] = None
        st.session_state["drainage_preview"] = None
        st.session_state["drainage_preview_request"] = None
        start_background_job(
            "Creating river network",
            "drainage_preview",
            compute_drainage_preview,
            active,
            float(area),
            signature=signature,
        )
        st.rerun()
    network_created = bool(st.session_state.get("network_created"))
    pending_job = st.session_state.get("background_job")
    routing_pending = bool(pending_job and pending_job["kind"] == "drainage_preview")
    preview_ready = (
        network_created and
        st.session_state.get("drainage_preview_request") == signature and
        st.session_state.get("drainage_preview") is not None
    )
    if preview_ready:
        lines, nodes, xs, ys, crs, cell_size = st.session_state["drainage_preview"]
    else:
        lines, nodes, xs, ys = [], [], np.empty((0, 2)), np.array([]),
        with rasterio.open(active) as source:
            crs, cell_size = source.crs, max(source.res)
        if routing_pending:
            river_controls.caption("Calculating channels; outlet selection will be enabled when routing finishes.")
        else:
            river_controls.caption("Click Create river network to calculate channels and enable outlet selection.")
    if st.session_state["result_dem"] and st.session_state["result_dem"] != dem_text.strip():
        st.session_state["result_folder"] = None
        st.session_state["hru_folder"] = None
        st.session_state["result_dem"] = None
        st.session_state["model_folder"] = None
        st.session_state["run_result"] = None
    overlay_request = (dem_text.strip(), landuse_text.strip(), soil_text.strip(),
                       float(slope_threshold), st.session_state["result_folder"],
                       str(land_lookup), str(soil_lookup))
    if st.session_state.get("hru_request") != overlay_request:
        st.session_state["hru_folder"] = None
        st.session_state["model_folder"] = None
        st.session_state["run_result"] = None

    dem = None
    bounds = None
    elevation_layer = None
    if dem_text.strip():
        try:
            candidate = dem_dataset_path(Path(dem_text).expanduser())
            if not candidate.exists():
                raise FileNotFoundError(f"DEM does not exist: {candidate}")
            bounds, _ = dem_bounds(candidate)
            elevation_layer = dem_overlay(str(candidate.resolve()), candidate.stat().st_mtime_ns)
            dem = candidate
        except Exception as error:
            centered_alert(f"Cannot read DEM: {error}")
    else:
        st.info("Select a DEM to zoom the satellite map to its extent and enable delineation.")

    with right:
        selected_outlet = st.session_state["outlet"]
        lat, lon = selected_outlet or (0.0, 0.0)
        current_delineation = (str(dem.resolve()) if dem else dem_text.strip(),
                               float(lon), float(lat), float(area), float(radius),
                               str(output_root))
        delineation_ready = (st.session_state["result_folder"] is not None and
                             st.session_state.get("delineation_request") == current_delineation)
        mode, highlighted, marker = "View", (), None
        network = gis_root / "riv1.shp"
        if not st.session_state.get("edited_basins") or not network.is_file():
            network = None
        editing_available = (delineation_ready
                             and "subbasin_outlets" in st.session_state["delineation_summary"]
                             and (not outlet_tracking or outlet_section.open))
        if editing_available:
            with basin_edit_controls:
                mode, highlighted, marker = basin_editor(st.session_state["result_folder"],
                                                         current_delineation, job_running, network=network)
        view = make_map(bounds, st.session_state["result_folder"], selected_outlet,
                        elevation_layer=elevation_layer,
                        hru_folder=st.session_state["hru_folder"] if mode == "View" else None,
                        river_lines=lines if network_created and mode == "View" else None,
                        show_all_rivers=not (delineation_ready and st.session_state.get("edited_basins")),
                        selected_basins=highlighted, split_network=network if mode == "Split" else None,
                        merging=mode == "Merge", fit_extent=not delineation_ready)
        if marker:
            folium.Marker(marker, tooltip="Proposed split", icon=folium.Icon(color="orange")).add_to(view)
        if step_notice:
            add_map_notice(view, step_notice)
        if preview_ready and lines and mode == "View":
            add_outlet_picker(view)
        if preview_ready and network_created and not lines:
            centered_alert("No connected channels. Reduce the stream threshold or enlarge the study area.", "warning")
        revision = st.session_state.get("basin_revision", "")
        if delineation_ready:
            BasinMapActions("View" if job_running else mode, revision,
                            st.session_state.get("basin_view_id", revision),
                            st.session_state["delineation_summary"].get("receiving_cells", []),
                            bool(marker), bounds).add_to(view)
        map_state = st_folium(view, height=740, width=None, key=f"delineation_{signature}_{revision}_{mode}",
            returned_objects=["last_clicked"] if mode == "Split" else [],
        )
        if editing_available and map_state and map_state.get("basin_action"):
            handle_basin_action(map_state["basin_action"], mode, st.session_state["result_folder"],
                                current_delineation, job_running, network)
        if mode == "Split" and not job_running and map_state and map_state.get("last_clicked"):
            click = map_state["last_clicked"]
            candidate = (revision, float(click["lng"]), float(click["lat"]))
            if candidate != st.session_state.get("basin_split_click"):
                st.session_state["basin_split_click"] = candidate
                st.rerun()
        clicked = map_state.get("outlet_candidate") if map_state else None
        if mode == "View" and clicked and preview_ready and lines and not job_running:
            new_outlet = (float(clicked["lat"]), float(clicked["lng"]))
            if new_outlet != st.session_state.get("last_map_click"):
                st.session_state["last_map_click"] = new_outlet
                x, y = Transformer.from_crs("EPSG:4326", crs, always_xy=True).transform(*new_outlet[::-1])
                distances = np.hypot(xs - x, ys - y)
                if network_created and lines and distances.size and distances.min() <= max(cell_size, radius):
                    st.session_state["outlet"] = tuple(nodes[distances.argmin()])
                else:
                    st.session_state["outlet"] = None
                st.rerun()
        if elevation_layer is not None:
            low, high = elevation_layer[2]
            st.caption(f"Use the map layer control to show/hide **Elevation** (colors span approximately {low:,.0f}-{high:,.0f} m).")
        if mode == "View" and st.session_state["hru_folder"] and (st.session_state["hru_folder"] / "hrus.shp").exists():
            category_legend(st.session_state["hru_folder"], slope_threshold)
    with outlet_controls.container():
        if mode == "View":
            st.caption("Right-click near a blue channel, then choose Select outlet here to snap it to the network.")
        if selected_outlet:
            st.write(f"{lat:.6f}°, {lon:.6f}°")
        elif st.session_state.get("last_map_click"):
            centered_alert("No channel near that point. Right-click closer to a blue line and confirm.", "warning")
        if st.session_state.get("edited_basins") and delineation_ready:
            st.caption("Delineating again restores the automatic subbasin boundaries.")
        if delineation_controls.button("Delineate basin", type="primary", width="stretch",
                                       disabled=dem is None or selected_outlet is None or job_running):
            destination = gis_root
            start_background_job(
                "Delineating basin from the selected outlet",
                "delineate",
                delineate,
                dem,
                lon,
                lat,
                destination,
                area,
                radius,
                destination=destination,
                dem_text=dem_text.strip(),
                lat=lat,
                lon=lon,
                request=current_delineation,
            )
            st.rerun()
        if st.session_state["result_folder"]:
            if delineation_ready:
                if st.session_state["delineation_summary"].get("touches_dem_edge"):
                    centered_alert("This basin reaches the DEM boundary. Its upstream area may be incomplete. Enlarge the study area and delineate again.", "warning")
                right.success("Delineation results are shown on the map and in the attribute tables below.")
            else:
                centered_alert("Delineation settings changed. Delineate again before continuing.", "warning")
    with hru_controls.container():
        if st.session_state["result_folder"]:
            if hru_controls.button(
                "Overlay land use, soil and slope", type="primary", width="stretch",
                disabled=(not delineation_ready or not landuse_text.strip() or
                          not soil_text.strip() or job_running),
            ):
                try:
                    folder = st.session_state["result_folder"]
                    for lookup in (land_lookup, soil_lookup):
                        if not lookup.is_file():
                            raise FileNotFoundError(f"Missing lookup table: {lookup}")
                    start_background_job(
                        "Creating HRUs",
                        "hru_overlay",
                        create_hru_overlay,
                        dem,
                        folder / "subbasins.tif",
                        dem_dataset_path(Path(landuse_text).expanduser()),
                        dem_dataset_path(Path(soil_text).expanduser()),
                        folder,
                        slope_threshold,
                        function_kwargs={
                            "landuse_lookup": land_lookup,
                            "soil_lookup": soil_lookup,
                        },
                        folder=folder,
                        request=overlay_request,
                    )
                    st.rerun()
                except Exception as error:
                    centered_alert(f"HRU overlay failed: {error}")

    if st.session_state["result_folder"]:
        folder = st.session_state["result_folder"]
        right.subheader("Attribute tables")
        hru_ready = (delineation_ready and st.session_state["hru_folder"] == folder and
                     st.session_state.get("hru_request") == overlay_request and
                     (folder / "hrus.shp").exists())
        tabs = right.tabs(["Subbasins", "Rivers", "Potential HRUs"] if hru_ready else ["Subbasins", "Rivers"])
        subbasin_tab, river_tab = tabs[:2]
        with subbasin_tab:
            rows = attribute_rows(folder / "subs1.shp")
            st.caption(f"{len(rows)} subbasins - all fields from subs1.shp")
            st.dataframe(rows, hide_index=True, width="stretch")
        with river_tab:
            rows = attribute_rows(folder / "riv1.shp")
            st.caption(f"{len(rows)} Selected rivers - all fields from riv1.shp")
            st.dataframe(rows, hide_index=True, width="stretch")
        if hru_ready:
            with tabs[2]:
                rows = attribute_rows(folder / "hrus.shp")
                st.caption(f"{len(rows)} unfiltered HRUs - class 1: <{slope_threshold:g}%, class 2: >={slope_threshold:g}%")
                st.dataframe(rows, hide_index=True, width="stretch")


    if folder := st.session_state["result_folder"]:
        with management_controls.container():
            reservoirs, management = setup_management(
                folder, database, hyras_start_year or current_year, hyras_end_year or current_year,
                model_inputs.reservoirs if model_inputs and not st.session_state.get("edited_basins") else (),
                model_inputs.management if model_inputs and not st.session_state.get("edited_basins") else (),
                job_running, hru_ready=hru_ready,
            )
    if not folder or not hru_ready:
        swat_controls.info("Delineate the basin and overlay HRUs before generating SWAT input files.")
    else:
        current_model_request = (current_delineation, overlay_request,
                                 str(gui_config_path(output_root)), str(database),
                                 get_hyras_data, hyras_start_year, hyras_end_year, reservoirs, management)
        if model_inputs is None:
            if get_hyras_data:
                swat_controls.caption(f"HYRAS data will be downloaded for {hyras_start_year}–{hyras_end_year} and used for each generated subbasin.")
            else:
                swat_controls.caption("Weather is averaged from the packaged daily NetCDF grids for each generated subbasin.")
        years_invalid = get_hyras_data and (
            hyras_start_year is None or hyras_end_year is None or
            hyras_start_year > hyras_end_year
        )
        if (output_root / "TxtInOut").exists():
            swat_controls.caption("Generating again creates a new folder and keeps the existing model.")
        if swat_controls.button("Generate SWAT TxtInOut", type="primary",
                                disabled=job_running or years_invalid):
            staging = None
            try:
                if st.session_state["overlay_summary"]["unassigned_cells"]:
                    raise ValueError("Some basin cells lack land-use or soil data; correct the rasters first")
                generation_root = model_generation_root(output_root)
                model_dir = generation_root / "TxtInOut"
                staging = generation_root / f".TxtInOut_build_{uuid4().hex[:8]}"
                selected_inputs = replace(
                    model_inputs or load_config(
                        PACKAGE_CONFIG,
                        validate_weather=False,
                        validate_executable=False,
                    )[0], dem=dem.resolve(),
                    landuse_lookup=land_lookup, soil_lookup=soil_lookup, qswat_database=database,
                    landuse=dem_dataset_path(Path(landuse_text).expanduser()).resolve(),
                    soil=dem_dataset_path(Path(soil_text).expanduser()).resolve(),
                    outlet_lon=float(lon), outlet_lat=float(lat),
                    subbasin_area_km2=float(area), snap_radius_m=float(radius),
                    subbasin_outlets=(tuple(st.session_state["delineation_summary"]["subbasin_outlets"])
                                      if st.session_state.get("edited_basins") else ()),
                    slope_threshold_percent=float(slope_threshold),
                    reservoirs=reservoirs, management=management,
                )
                run_config = save_gui_config(
                    selected_inputs,
                    output_root=generation_root,
                    outlet_lon=float(lon),
                    outlet_lat=float(lat),
                    use_hyras=get_hyras_data,
                    start_year=hyras_start_year,
                    end_year=hyras_end_year,
                    session_state=st.session_state,
                    template_config=gui_config_path(output_root),
                )
                selected_inputs = replace(selected_inputs, namelist=run_config)
                manifest = {
                    "namelist": str(selected_inputs.namelist),
                    "input_files": {field: str(getattr(selected_inputs, field)) for field in PATH_FIELDS},
                    "delineation": st.session_state.get("delineation_summary"),
                    "overlay": st.session_state.get("overlay_summary"),
                    "gis": str(folder), "model": str(model_dir),
                }
                start_background_job(
                    "Writing SWAT input files",
                    "write_swat_input",
                    write_swat_input_job,
                    selected_inputs,
                    folder,
                    generation_root,
                    staging,
                    model_dir,
                    manifest,
                    function_kwargs={
                        "use_hyras": get_hyras_data,
                        "hyras_start_year": hyras_start_year,
                        "hyras_end_year": hyras_end_year,
                    },
                    model_dir=model_dir,
                    request=current_model_request,
                )
                st.rerun()
            except Exception as error:
                if staging is not None and staging.exists():
                    shutil.rmtree(staging)
                centered_alert(f"SWAT input generation failed: {error}")
        model_dir = st.session_state["model_folder"]
        model_ready = (model_dir is not None and model_dir.is_dir() and
                       st.session_state["model_request"] == current_model_request)
        if model_ready:
            swat_controls.caption(f"TxtInOut folder: {model_dir}")
            if is_hosted_streamlit() and swat_controls.button(
                "Prepare model setup ZIP", key="prepare_model_zip", disabled=job_running,
                help="Package the current model, maps, weather and settings for download.",
                width="stretch",
            ):
                try:
                    swat_controls.download_button(
                        "Download model setup session (ZIP)",
                        data=model_setup_session_zip(output_root, folder, model_dir, dem=dem),
                        file_name="model_setup_session.zip",
                        mime="application/zip", on_click="ignore", width="stretch",
                        type="primary",
                    )
                except (OSError, ValueError) as error:
                    swat_controls.error(f"Could not prepare model setup download: {error}")


if __name__ == "__main__":
    main()



