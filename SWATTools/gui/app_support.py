"""Shared helpers used by the Streamlit application entry point."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace
import html
from io import BytesIO
import json
import shutil
import tempfile
from pathlib import Path
from typing import Any, Callable, Mapping
from uuid import uuid4
from zipfile import ZIP_DEFLATED, ZipFile

import folium
from branca.element import MacroElement, Template
import streamlit as st

from SWATTools.gui.workflow import reset_area
from SWATTools.run_model.config import run_swat_from_config
from SWATTools.model_setup.swat2012_writer import write_txtinout
from SWATTools.model_setup.weather import download_hyras_data, extract_subbasin_weather

DATA = Path(__file__).resolve().parent.parent / "data"
DEFAULT_DATA = DATA / "default_data"
USER_DATA = DATA / "user_data"
DEM_LANDUSE_SOIL = DATA / "dem_landuse_soil"
JOB_EXECUTOR = ThreadPoolExecutor(max_workers=1, thread_name_prefix="swat-gui")
STREAMLIT_AOI_LIMIT_KM2 = 2000


class RectangleAreaOverlay(MacroElement):
    """Update the rectangle area label immediately in the Leaflet client."""

    _template = Template("""
    {% macro script(this, kwargs) %}
    var map = {{ this._parent.get_name() }};
    var rectangles = {{ this.rectangles.get_name() }};
    var labels = {{ this.labels.get_name() }};
    L.drawLocal.draw.toolbar.buttons.rectangle = 'Select a study area in Germany';
    L.drawLocal.draw.handlers.rectangle.tooltip.start =
        'Click and drag to select a study area in Germany.';
    L.drawLocal.draw.handlers.simpleshape.tooltip.end =
        'Release to finish. This version supports study areas in Germany only.';
    map.on('draw:created', function(event) {
        rectangles.clearLayers();
        labels.clearLayers();
        var bounds = event.layer.getBounds();
        var areaKm2 = L.GeometryUtil.geodesicArea(event.layer.getLatLngs()[0]) / 1000000;
        var areaText = areaKm2.toLocaleString(undefined, {maximumFractionDigits: 2,
                                                          minimumFractionDigits: 2}) + ' km<sup>2</sup>';
        var areaWarning = ({{ 'true' if this.hosted else 'false' }} && areaKm2 > {{ this.limit }})
            ? '<span style="display:block;color:#b45309;font-size:11px;line-height:1.35;'
              + 'margin-top:5px;max-width:230px;white-space:normal">'
              + 'For Streamlit hosting, select less than 2,000 km<sup>2</sup> due to compute limits.'
              + '</span>' : '';
        L.marker(bounds.getCenter(), {
            interactive: false,
            icon: L.divIcon({className: 'swat-area-badge', html:
                '<div style="width:max-content;white-space:nowrap;transform:translate(-50%,-50%);'
                + 'background:rgba(255,255,255,.96);border:1px solid rgba(0,158,122,.3);'
                + 'border-radius:12px;padding:8px 12px;box-shadow:0 6px 20px rgba(0,0,0,.2);'
                + 'font-family:system-ui,sans-serif;pointer-events:none">'
                + '<span style="display:block;color:#007d65;font-size:10px;font-weight:700;'
                + 'letter-spacing:.08em">AREA OF INTEREST</span>'
                + '<strong style="display:block;color:#173b35;font-size:17px;line-height:1.3">'
                + areaText + '</strong>' + areaWarning + '</div>'})
        }).addTo(labels);
    });
    map.on('draw:deleted', function() { labels.clearLayers(); });
    {% endmacro %}
    """)

    def __init__(self, rectangles: folium.FeatureGroup, labels: folium.FeatureGroup,
                 hosted: bool) -> None:
        super().__init__()
        self._name = "RectangleAreaOverlay"
        self.rectangles = rectangles
        self.labels = labels
        self.hosted = hosted
        self.limit = STREAMLIT_AOI_LIMIT_KM2


def session_zip(roots: Mapping[str, Path], files: Mapping[str, Path] | None = None,
                generated: Mapping[str, bytes] | None = None) -> bytes:
    """Archive only explicit session outputs, preserving their relative folders."""
    archive = BytesIO()
    names: set[str] = set()
    with ZipFile(archive, "w", compression=ZIP_DEFLATED) as zipped:
        for prefix, root in roots.items():
            if not root.is_dir():
                continue
            resolved_root = root.resolve()
            for path in sorted(root.rglob("*")):
                if path.is_file() and path.resolve().is_relative_to(resolved_root):
                    name = f"{prefix}/{path.relative_to(root).as_posix()}"
                    if name not in names:
                        zipped.write(path, arcname=name)
                        names.add(name)
        for name, path in (files or {}).items():
            if path.is_file() and name not in names:
                zipped.write(path, arcname=name)
                names.add(name)
        for name, data in (generated or {}).items():
            if name not in names:
                zipped.writestr(name, data)
                names.add(name)
    return archive.getvalue()


def model_setup_session_zip(output_root: Path, gis_folder: Path, model_dir: Path, *,
                            dem: Path | None = None) -> bytes:
    """Package current model generation and GIS, excluding earlier generations."""
    output_root = output_root.resolve()
    generation = model_dir.resolve().parent
    if not gis_folder.resolve().is_relative_to(output_root) or not generation.is_relative_to(output_root):
        raise ValueError("Generated files must be inside the session output folder")
    files = {
        name: generation / name for name in
        ("config.json", "manifest.json", "parameter_selection.json", "output_extraction.json",
         "water_bodies.sqlite")
    }
    if not files["config.json"].is_file():
        files["config.json"] = generation / "GUI" / "config.json"
    # An edited GIS directory does not contain the original clipped DEM.
    if dem and dem.resolve().parent == output_root / "GIS" and dem.name.startswith("dem_aoi_"):
        files[f"GIS/{dem.name}"] = dem
    return session_zip(
        {"GIS": gis_folder, "TxtInOut": model_dir, "weather": generation / "weather"},
        files=files,
    )


def get_step_notice() -> str | None:
    return st.session_state.pop("step_notice", None)


def centered_alert(message: object, kind: str = "error") -> None:
    """Show a dismissible warning/error notification centered over the app."""
    kind = "warning" if kind == "warning" else "error"
    title = "Warning" if kind == "warning" else "Error"
    alert_id = f"swat-alert-{uuid4().hex}"
    safe_message = html.escape(str(message)).replace("\n", "<br>")
    st.markdown(
        f"""<div id="{alert_id}" class="swat-centered-alert swat-centered-alert-{kind}" role="alert">
          <div class="swat-centered-alert-title">{title}</div>
          <div class="swat-centered-alert-message">{safe_message}</div>
          <button type="button" aria-label="Dismiss {title.lower()}" onclick="document.getElementById('{alert_id}').remove()">&times;</button>
        </div>""",
        unsafe_allow_html=True,
    )


def clear_generated_outputs() -> None:
    """Clear workflow state when the selected output root changes."""
    st.session_state.update(
        active_dem=None,
        network_created=False,
        network_signature=None,
        outlet=None,
        last_map_click=None,
        result_folder=None,
        result_dem=None,
        delineation_request=None,
        delineation_summary=None,
        edited_basins=False,
        basin_history=[],
        basin_split_click=None,
        hru_folder=None,
        hru_request=None,
        overlay_summary=None,
        model_folder=None,
        model_request=None,
        run_result=None,
        drainage_preview=None,
        drainage_preview_request=None,
    )
    st.session_state.pop("study_drawings", None)
    st.session_state.pop("study_map_seed", None)


def workflow_sidebar_step(stage: str, number: int, title: str, *, expanded: bool = False):
    """Create a numbered, collapsible workflow box in the sidebar."""
    section = st.sidebar.container(key=f"workflow_stage_{stage}_{number}")
    return section.expander(f"{number}. {title}", expanded=expanded)


def select_stage(stage: str) -> None:
    if stage == "about":
        st.session_state["about_panel_open"] = True
        return
    st.session_state["about_panel_open"] = False
    if stage != st.session_state["active_stage"]:
        st.session_state["active_stage"] = stage
        st.session_state.pop("study_map_seed", None)
        if "stage" in st.query_params:
            del st.query_params["stage"]


def save_model_setting(setting: str, widget_key: str) -> None:
    st.session_state[setting] = st.session_state[widget_key]


def save_default_data_setting() -> None:
    st.session_state["use_default_data"] = st.session_state["_use_default_data_widget"]


def model_number_input(label: str, setting: str, *, min_value: float,
                       step: float, help: str | None = None) -> float:
    """Keep model settings independent of widgets that may be unmounted."""
    widget_key = f"_model_{setting}"
    st.session_state[widget_key] = st.session_state[setting]
    return st.number_input(label, min_value=min_value, step=step, help=help,
                           key=widget_key, on_change=save_model_setting,
                           args=(setting, widget_key))


def background_job_running() -> bool:
    """Return whether a long-running workflow operation is still active."""
    job = st.session_state.get("background_job")
    return bool(job and not job["future"].done())


def model_generation_root(output_root: Path) -> Path:
    """Keep earlier model, weather and manifest files when generating again."""
    if not any(path.exists() or path.is_symlink() for path in
               (output_root / "TxtInOut", output_root / "weather", output_root / "manifest.json")):
        return output_root
    generations = output_root / "model_generations"
    generations.mkdir(parents=True, exist_ok=True)
    return Path(tempfile.mkdtemp(prefix="model_", dir=generations))


def start_background_job(
    label: str,
    kind: str,
    function: Callable[..., Any],
    *args: Any,
    function_kwargs: dict[str, Any] | None = None,
    **metadata: Any,
) -> bool:
    """Submit a workflow operation without blocking Streamlit's script run."""
    if background_job_running():
        return False
    st.session_state["background_job"] = {
        "label": label,
        "kind": kind,
        "future": JOB_EXECUTOR.submit(function, *args, **(function_kwargs or {})),
        "metadata": metadata,
    }
    return True


def apply_background_job_result(job: dict[str, Any], result: Any) -> None:
    """Apply a completed worker result to Streamlit session state."""
    kind = job["kind"]
    metadata = job["metadata"]
    if kind == "calibration_manual_run":
        st.session_state["calibration_manual_result"] = result
        st.session_state["step_notice"] = "SWAT completed with the selected parameter values."
    elif kind == "calibration_automatic_run":
        st.session_state["calibration_automatic_result"] = result
        st.session_state["step_notice"] = "SWAT ensemble completed and scored."
    elif kind == "extract_dem":
        reset_area()
        st.session_state["drainage_preview"] = None
        st.session_state["drainage_preview_request"] = None
        st.session_state["active_dem"] = result
        st.session_state["step_notice"] = (
            "DEM extraction completed. Continue with 2. Create river network."
        )
    elif kind == "drainage_preview":
        st.session_state["drainage_preview"] = result
        st.session_state["drainage_preview_request"] = metadata["signature"]
        if result[0]:
            st.session_state["step_notice"] = (
                "All rivers ready. Right-click near a channel to select an outlet."
            )
    elif kind == "delineate":
        if metadata.get("edited"):
            state = st.session_state
            previous = {key: state.get(key) for key in (
                "result_folder", "delineation_summary", "edited_basins", "hru_folder",
                "hru_request", "overlay_summary", "model_folder", "model_request", "run_result",
            )}
            state.setdefault("basin_history", []).append(previous)
        else:
            st.session_state["basin_history"] = []
            st.session_state["basin_view_id"] = uuid4().hex
        st.session_state["edited_basins"] = metadata.get("edited", False)
        st.session_state["basin_revision"] = uuid4().hex
        st.session_state["basin_split_click"] = None
        st.session_state.update(hru_request=None, overlay_summary=None, model_request=None)
        st.session_state["result_folder"] = metadata["destination"]
        st.session_state["hru_folder"] = None
        st.session_state["result_dem"] = metadata["dem_text"]
        st.session_state["outlet"] = (metadata["lat"], metadata["lon"])
        st.session_state["delineation_request"] = metadata["request"]
        st.session_state["delineation_summary"] = result
        st.session_state["model_folder"] = None
        st.session_state["run_result"] = None
        st.session_state["step_notice"] = (
            "Subbasins updated. Recreate HRUs and review management assignments."
            if metadata.get("edited") else "Basin delineation completed. Edit subbasins or continue with 4. Create HRUs."
        )
    elif kind == "hru_overlay":
        st.session_state["hru_folder"] = metadata["folder"]
        st.session_state["hru_request"] = metadata["request"]
        st.session_state["overlay_summary"] = result
        st.session_state["model_folder"] = None
        st.session_state["run_result"] = None
        st.session_state["step_notice"] = (
            "HRU overlay completed. Customize 5. Management or continue with 6. Write SWAT input."
        )
    elif kind == "write_swat_input":
        st.session_state["model_folder"] = metadata["model_dir"]
        st.session_state["model_request"] = metadata["request"]
        st.session_state["run_result"] = None
        st.session_state["step_notice"] = (
            "SWAT input files created. Add swat.exe to TxtInOut before running SWAT."
        )


@st.fragment(run_every="1s")
def render_background_job() -> None:
    """Poll the worker and refresh the full page when it completes."""
    job = st.session_state.get("background_job")
    if not job:
        return
    future = job["future"]
    if not future.done():
        detail = (
            "The map still shows the DEM. Channels will appear when routing finishes."
            if job["kind"] == "drainage_preview" else
            "The page will update when this step finishes."
        )
        st.markdown(
            '<div class="swat-job-status" role="status">'
            '<span class="swat-job-spinner" aria-hidden="true"></span>'
            f'<div><strong>{html.escape(job["label"])}</strong><br>{detail}</div></div>',
            unsafe_allow_html=True,
        )
        return
    st.session_state.pop("background_job", None)
    try:
        apply_background_job_result(job, future.result())
    except Exception as error:
        st.session_state["background_job_error"] = f"{job['label']} failed: {error}"
    st.rerun(scope="app")


def write_swat_input_job(
    selected_inputs: Any,
    gis_folder: Path,
    output_root: Path,
    staging: Path,
    model_dir: Path,
    manifest: dict[str, Any],
    use_hyras: bool = False,
    hyras_start_year: int | None = None,
    hyras_end_year: int | None = None,
) -> dict[str, Any]:
    """Write SWAT inputs in the worker and publish the completed manifest."""
    try:
        weather_folder = output_root / "weather"
        weather_source = DATA / "metero_data"
        if use_hyras:
            download_hyras_data(
                start=hyras_start_year,
                end=hyras_end_year,
                output_folder=weather_source,
            )
        extract_subbasin_weather(
            gis_folder / "subs1.shp",
            start_year=hyras_start_year if use_hyras else None,
            end_year=hyras_end_year if use_hyras else None,
            output_folder=weather_folder,
            source_folder=weather_source,
        )
        manifest["weather"] = {
            "source": "HYRAS" if use_hyras else "packaged",
            "start_year": hyras_start_year if use_hyras else None,
            "end_year": hyras_end_year if use_hyras else None,
        }
        selected_inputs = replace(
            selected_inputs,
            precipitation_station_list=weather_folder / "precipitation_list.txt",
            temperature_station_list=weather_folder / "temperature_min_max_list.txt",
            climate_data_dir=weather_folder,
        )
        model_summary = write_txtinout(selected_inputs, gis_folder, staging)
        staging.rename(model_dir)
        manifest["txtinout"] = model_summary
        manifest["gis"] = str(gis_folder)
        manifest["model"] = str(model_dir)
        (output_root / "manifest.json").write_text(
            json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
        )
        return model_summary
    except Exception:
        if staging.exists():
            shutil.rmtree(staging)
        raise


__all__ = [
    "DATA",
    "DEM_LANDUSE_SOIL",
    "RectangleAreaOverlay",
    "STREAMLIT_AOI_LIMIT_KM2",
    "apply_background_job_result",
    "background_job_running",
    "centered_alert",
    "clear_generated_outputs",
    "get_step_notice",
    "model_number_input",
    "model_generation_root",
    "render_background_job",
    "run_swat_from_config",
    "save_default_data_setting",
    "save_model_setting",
    "select_stage",
    "start_background_job",
    "model_setup_session_zip",
    "session_zip",
    "write_swat_input_job",
]
