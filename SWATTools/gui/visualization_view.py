"""Spatial and temporal views of completed calibration runs."""
from __future__ import annotations

from collections import Counter
from pathlib import Path

import altair as alt
from branca.colormap import LinearColormap
from branca.element import MacroElement, Template
import folium
import pandas as pd
import streamlit as st
from pyproj import Geod
from streamlit_folium import st_folium

from SWATTools.gui.app_support import workflow_sidebar_step
from SWATTools.gui.map_view import compact_map_controls, shapefile_geojson
from SWATTools.gui.workflow import is_hosted_streamlit
from SWATTools.run_model.output_catalogue import output_catalogue, output_columns
from SWATTools.run_model.visualization import measurement_grid

BASEMAPS = {"OpenStreetMap": "OpenStreetMap", "Satellite imagery": "Esri.WorldImagery"}
LAYERS = {
    "River reach": ("riv1.shp", "output.rch", "Subbasin"),
    "Subbasin": ("subs1.shp", "output.sub", "Subbasin"),
    "HRU": ("hrus.shp", "output.hru", "HRU_ID"),
}
COLORS = ["#fff4bc", "#86dac4", "#1aada2", "#1874a2", "#163064"]
WGS84 = Geod(ellps="WGS84")


def _upstream_marker(coordinates: list, distance: float) -> tuple[float, float]:
    """Walk upstream along a reach by a distance in meters."""
    downstream = coordinates[-1][:2]
    for upstream in reversed(coordinates[:-1]):
        upstream = upstream[:2]
        bearing, _, length = WGS84.inv(*downstream, *upstream)
        if length >= distance:
            lon, lat, _ = WGS84.fwd(*downstream, bearing, distance)
            return lon, lat
        distance -= length
        downstream = upstream
    return tuple(downstream)


class _RememberBasemap(MacroElement):
    """Keep the Leaflet choice when Streamlit rebuilds the results map."""

    _template = Template("""
        {% macro script(this, kwargs) %}
        {
            const map = {{ this._parent.get_name() }};
            const layers = {
                {% for layer in this.layers %}
                {{ layer.layer_name | tojson }}: {{ layer.get_name() }},
                {% endfor %}
            };
            const key = "swat-visualization-basemap";
            try {
                const saved = sessionStorage.getItem(key);
                if (Object.hasOwn(layers, saved) && !map.hasLayer(layers[saved])) {
                    Object.values(layers).forEach(layer => map.removeLayer(layer));
                    map.addLayer(layers[saved]);
                }
                map.on("baselayerchange", event => sessionStorage.setItem(key, event.name));
            } catch (_) {
                // The in-map switcher still works if browser storage is disabled.
            }
        }
        {% endmacro %}
    """)

    def __init__(self, layers: list[folium.TileLayer]) -> None:
        super().__init__()
        self.layers = layers


@st.cache_data(max_entries=6, show_spinner="Reading simulation results…")
def _grid(path: Path, variable: str, revision: tuple[int, int]) -> pd.DataFrame:
    return measurement_grid(path, variable)


@st.cache_data(max_entries=6, show_spinner=False)
def _features(path: Path, revision: tuple[int, ...]) -> dict:
    return shapefile_geojson(path)


def _map(data: dict, layer: str, field: str, grid: pd.DataFrame,
         snapshot: pd.Series | None, label: str, opacity: float = 1.0) -> folium.Map:
    view = folium.Map(tiles=None, control_scale=True, prefer_canvas=True)
    compact_map_controls(view)
    basemaps = [
        folium.TileLayer(tiles, name=name, show=name == "Satellite imagery",
                         class_name="swat-viz-tiles").add_to(view)
        for name, tiles in BASEMAPS.items()
    ]
    river = layer == "River reach"
    low, high = float(grid.min().min()), float(grid.max().max())
    scale = LinearColormap(COLORS, vmin=low, vmax=high, caption=label)
    if snapshot is not None and low != high:
        scale.add_to(view)
    nodes = []
    endpoints = Counter(
        tuple(feature["geometry"]["coordinates"][-1][:2]) for feature in data["features"]
    ) if river else Counter()
    for feature in data["features"]:
        ident = int(feature["properties"][field])
        value = snapshot.get(ident) if snapshot is not None else None
        color = "#c1cbd0"
        detail = "No output"
        if snapshot is None and ident in grid:
            color, detail = "#118882", "View time series"
        elif pd.notna(value):
            color = scale(value) if high != low else COLORS[2]
            detail = f"{value:,.4g}"
        props = {"id": ident, "detail": detail, "color": color}
        feature["properties"] = props
        if river:
            # Only reaches with a shared downstream endpoint need an offset.
            coordinates = feature["geometry"]["coordinates"]
            endpoint = tuple(coordinates[-1][:2])
            marker = _upstream_marker(coordinates, 10.0) if endpoints[endpoint] > 1 else endpoint
            nodes.append({"type": "Feature", "properties": props, "geometry": {
                "type": "Point", "coordinates": marker}})

    def style(feature: dict) -> dict:
        color = feature["properties"]["color"]
        point = feature["geometry"]["type"] == "Point"
        return {"color": "#ffffff" if point else color if river else "#365964",
                "weight": 1.5 if point else 4 if river else 0.8,
                "opacity": opacity, "fillColor": color, "fillOpacity": opacity}

    for collection in ([data, {"type": "FeatureCollection", "features": nodes}] if river else [data]):
        folium.GeoJson(
            collection, style_function=style, marker=folium.CircleMarker(radius=6, fill=True),
            highlight_function=lambda _: {"color": "#ed822f", "weight": 3},
            tooltip=folium.GeoJsonTooltip(
                fields=["id", "detail"], aliases=[layer, label if snapshot is not None else ""],
                class_name="swat-viz-tooltip", opacity=1,
            ),
        ).add_to(view)
    folium.LayerControl(position="topleft").add_to(view)
    _RememberBasemap(basemaps).add_to(view)
    view.fit_bounds(view.get_bounds(), padding=(25, 25), max_zoom=16)
    return view


def _series(values: pd.Series, label: str) -> None:
    table = values.rename("value").reset_index()
    base = alt.Chart(table).encode(
        x=alt.X("date:T", title=None, axis=alt.Axis(grid=False)),
        y=alt.Y("value:Q", title=label, scale=alt.Scale(zero=False)),
    )
    hover = alt.selection_point(fields=["date"], nearest=True, on="pointerover",
                                clear="pointerout", empty=False)
    area = base.mark_area(color=alt.Gradient(
        gradient="linear", x1=0, x2=0, y1=0, y2=1,
        stops=[alt.GradientStop(offset=0, color="#58cabc"),
               alt.GradientStop(offset=1, color="#ffffff")]), opacity=0.45).encode(
                   y2=alt.Y2(datum=float(values.min())))
    line = base.mark_line(color="#087875", strokeWidth=1.8, point=len(table) < 3)
    points = base.mark_circle(size=75, color="#e37629").encode(
        opacity=alt.condition(hover, alt.value(1), alt.value(0)),
        tooltip=[alt.Tooltip("date:T", format="%d %b %Y"),
                 alt.Tooltip("value:Q", title=label, format=",.5g")]).add_params(hover)
    st.altair_chart((area + line + points).properties(height=310).interactive(bind_y=False),
                     width="stretch", key="viz_chart")
    for col, title, value in zip(st.columns(3), ("Minimum", "Mean", "Maximum"),
                                 (values.min(), values.mean(), values.max())):
        col.metric(title, f"{value:,.4g}")


VISUALIZATION_STEPS = ("Choose view", "Select data sources", "Select layer and variable")


def render_visualization() -> None:
    """Use setup GIS and the latest successful manual run unless overridden locally."""
    state = st.session_state
    view_section = workflow_sidebar_step("visualization", 1, VISUALIZATION_STEPS[0], expanded=True)
    mode = view_section.segmented_control("View", ["Spatial", "Temporal"], default="Spatial",
                                  selection_mode="single", key="viz_mode")
    setup_folder = state.get("result_folder") or state.get("hru_folder")
    run = state.get("calibration_manual_model_dir") if state.get("calibration_manual_result") else None
    sources = workflow_sidebar_step("visualization", 2, VISUALIZATION_STEPS[1],
                                    expanded=not (setup_folder and run))
    display = workflow_sidebar_step("visualization", 3, VISUALIZATION_STEPS[2], expanded=True)
    layer = display.selectbox("Layer", list(LAYERS), key="viz_layer")
    shape_name, filename, field = LAYERS[layer]
    folder = state.get("hru_folder" if layer == "HRU" else "result_folder")
    if not is_hosted_streamlit():
        with sources:
            shared_folder = st.text_input(
                "Setup shapefile folder", key="viz_folder",
                placeholder=str(setup_folder or "Path to setup GIS folder"),
                help="Use one folder containing riv1.shp, subs1.shp and hrus.shp.",
            ).strip()
            folder = shared_folder or folder or setup_folder
            run = st.text_input("Completed TxtInOut folder", str(run or ""), key=f"viz_run_{run}")
    else:
        sources.caption("Uses GIS from Model setup and the latest completed manual Calibration run.")
    if not folder or not run:
        st.info("Create the watershed maps in Model setup and complete a manual run in Calibration.")
        return
    path = Path(run).expanduser() / filename
    shapes = Path(folder).expanduser() / shape_name
    try:
        catalogue = output_catalogue()
        names = [name for name in output_columns(path)
                 if (filename, name) in catalogue and name != "gis"]
        if not names:
            st.warning("No measurements were printed for this layer.")
            return
        default = "flow_out_cms" if layer == "River reach" else "precip_mm"
        name = display.selectbox("Variable", names, index=names.index(default) if default in names else 0,
                                 key=f"viz_variable_{layer}", format_func=lambda x: catalogue[filename, x].label)
        variable = catalogue[filename, name]
        label = name + (f" ({variable.unit})" if variable.unit else "")
        data = _features(shapes, tuple(shapes.with_suffix(ext).stat().st_mtime_ns
                                       for ext in (".shp", ".dbf", ".prj")))
        grid = _grid(path, name, (path.stat().st_mtime_ns, path.with_name("file.cio").stat().st_mtime_ns))
        ids = {int(f["properties"][field]) for f in data["features"]}
        if grid.empty or not set(grid).issubset(ids):
            st.warning("No matching results. Check that the selected maps and run belong together.")
            return
        st.caption(f"**{variable.description.capitalize()}**  ·  {label}  ·  "
                   f"{grid.index[0]:%d %b %Y} – {grid.index[-1]:%d %b %Y}  ·  "
                   f"{len(grid.columns):,} of {len(ids):,} features with results")
        display.caption(f"{shape_name}  ·  {filename}  ·  Gray indicates missing output.")
        if mode != "Temporal":
            opacity = display.slider("Result opacity", 0, 100, 100, step=5, format="%d%%",
                                  key="viz_opacity")
            dates = grid.index.date.tolist()
            day = st.select_slider("Reporting date", options=dates, key=f"viz_day_{path}",
                                   format_func=lambda d: d.strftime("%d %b %Y")) if len(dates) > 1 else dates[0]
            view = _map(data, layer, field, grid, grid.loc[pd.Timestamp(day)], label, opacity / 100)
            st_folium(view, height=550, width=None, returned_objects=[], key=f"viz_snapshot_{layer}")
            st.caption(f"Full-run scale: {grid.min().min():,.4g} – {grid.max().max():,.4g} "
                       f"{variable.unit}. Colors stay consistent across dates.")
            return
        left, right = st.columns([1, 1.2])
        with left:
            st.caption("Click a reach or its downstream node." if layer == "River reach"
                       else "Click a colored polygon to inspect its series.")
            event = st_folium(_map(data, layer, field, grid, None, label), width=None, height=485,
                              returned_objects=["last_active_drawing", "last_object_clicked_count"],
                              key=f"viz_picker_{layer}_{path}")
        with right:
            key = f"viz_id_{layer}_{path}"
            clicked = (event.get("last_active_drawing") or {}).get("properties", {}).get("id")
            token = (clicked, event.get("last_object_clicked_count"))
            if clicked is None:
                state.pop(key + "_click", None)
            elif token != state.get(key + "_click"):
                state[key + "_click"] = token
                if clicked in grid:
                    state[key] = clicked
                else:
                    st.info(f"{layer} {clicked} has no output. Choose a colored feature.")
            selected = st.selectbox(f"{layer} ID", list(grid.columns), key=key)
            _series(grid[selected], label)
    except (OSError, ValueError, KeyError, IndexError) as error:
        st.warning(f"Could not match {shape_name} to {filename}: {error}")
