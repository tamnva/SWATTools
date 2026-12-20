"""Map rendering helpers for the Streamlit watershed workflow."""

from __future__ import annotations

import html
from functools import lru_cache
from pathlib import Path

import fiona
import folium
from branca.element import MacroElement, Template
from folium.utilities import JsCode
import numpy as np
import rasterio
import streamlit as st
from matplotlib import colormaps
from pyproj import Transformer
from rasterio.enums import Resampling
from rasterio.transform import from_bounds
from rasterio.warp import reproject, transform_bounds
from shapely.geometry import mapping, shape
from shapely.ops import transform as transform_geometry


@st.cache_resource(max_entries=2, show_spinner=False)
def dem_bounds(path: Path) -> tuple[list[list[float]], object]:
    with rasterio.open(path) as source:
        if source.crs is None:
            raise ValueError("The DEM has no coordinate reference system")
        west, south, east, north = transform_bounds(source.crs, "EPSG:4326", *source.bounds)
        return [[south, west], [north, east]], source.transform


@lru_cache(maxsize=2)
def dem_overlay(path_text: str, modified_ns: int) -> tuple[np.ndarray, list[list[float]], tuple[float, float]]:
    """Reproject and color a downsampled DEM for a transparent Leaflet layer."""
    del modified_ns  # Part of the cache key so replacing a DEM refreshes the map.
    with rasterio.open(path_text) as source:
        west, south, east, north = transform_bounds(source.crs, "EPSG:4326", *source.bounds)
        scale = min(1.0, 1200 / max(source.width, source.height))
        width = max(1, round(source.width * scale))
        height = max(1, round(source.height * scale))
        elevation = np.full((height, width), np.nan, dtype=np.float32)
        reproject(
            source=rasterio.band(source, 1), destination=elevation,
            src_transform=source.transform, src_crs=source.crs, src_nodata=source.nodata,
            dst_transform=from_bounds(west, south, east, north, width, height),
            dst_crs="EPSG:4326", dst_nodata=np.nan, resampling=Resampling.bilinear,
        )
    valid = np.isfinite(elevation)
    if not valid.any():
        raise ValueError("The DEM has no valid elevations to display")
    low, high = np.percentile(elevation[valid], [2, 98])
    if high <= low:
        high = low + 1
    colors = colormaps["terrain"](np.clip((elevation - low) / (high - low), 0, 1))
    rgba = (colors * 255).astype(np.uint8)
    rgba[..., 3] = np.where(valid, 255, 0).astype(np.uint8)
    return rgba, [[south, west], [north, east]], (float(low), float(high))


def shapefile_geojson(path: Path) -> dict:
    """Read a shapefile and project its geometries to map longitude/latitude."""
    with fiona.open(path) as source:
        project = Transformer.from_crs(source.crs, "EPSG:4326", always_xy=True).transform
        features = [
            {"type": "Feature", "geometry": mapping(transform_geometry(project, shape(item["geometry"]))),
             "properties": dict(item["properties"])}
            for item in source
        ]
    return {"type": "FeatureCollection", "features": features}


def attribute_rows(path: Path) -> list[dict]:
    """Return every DBF attribute row from a result shapefile."""
    with fiona.open(path) as source:
        return [dict(feature["properties"]) for feature in source]


def compact_map_controls(map_view: folium.Map) -> None:
    """Reduce labels and controls inside the Folium iframe."""
    # Folium is rendered in an iframe, so it needs its own copy of the stylesheet.
    css = Path(__file__).with_name("styles.css").read_text(encoding="utf-8")
    map_view.get_root().header.add_child(folium.Element(f"<style>{css}</style>"))


def add_map_notice(map_view: folium.Map, message: str) -> None:
    """Add a centered, dismissible five-second workflow notice to a Folium map."""
    safe_message = html.escape(message)
    map_view.get_root().html.add_child(folium.Element(f"""
    <div id="swat-step-notice" class="swat-step-notice" role="status">
      <span>{safe_message}</span>
      <button type="button" aria-label="Dismiss notification"
              onclick="document.getElementById('swat-step-notice').remove()">×</button>
    </div>
    <style>
      .swat-step-notice {{position:absolute;top:50%;left:50%;transform:translate(-50%,-50%);
        z-index:10000;display:flex;align-items:center;gap:.8rem;max-width:min(32rem,80%);
        padding:1rem 1.2rem;border:1px solid rgba(255,255,255,.55);border-radius:12px;
        background:rgba(17,62,74,.94);color:#fff;box-shadow:0 8px 26px rgba(0,0,0,.35);
        font:600 14px/1.45 system-ui,sans-serif;text-align:center}}
      .swat-step-notice button {{flex:0 0 auto;border:0;background:transparent;color:#fff;
        font-size:1.35rem;line-height:1;cursor:pointer;padding:0 .1rem}}
      .swat-step-notice button:hover {{color:#f0b45b}}
    </style>
    <script>
      window.setTimeout(function() {{
        var notice = document.getElementById('swat-step-notice');
        if (notice) notice.remove();
      }}, 5000);
    </script>
    """))


@lru_cache(maxsize=12)
def category_overlay(path_text: str, modified_ns: int) -> tuple[np.ndarray, list[list[float]]]:
    """Color an aligned category raster for a toggleable Leaflet image layer."""
    del modified_ns
    with rasterio.open(path_text) as source:
        categories = np.unique(source.read(1, masked=True).compressed())
        west, south, east, north = transform_bounds(source.crs, "EPSG:4326", *source.bounds)
        scale = min(1.0, 1200 / max(source.width, source.height))
        width, height = max(1, round(source.width * scale)), max(1, round(source.height * scale))
        values = np.full((height, width), -1, dtype=np.int32)
        reproject(
            source=rasterio.band(source, 1), destination=values,
            src_transform=source.transform, src_crs=source.crs, src_nodata=source.nodata,
            dst_transform=from_bounds(west, south, east, north, width, height),
            dst_crs="EPSG:4326", dst_nodata=-1, resampling=Resampling.nearest,
        )
    valid = values != -1
    rgba = np.zeros((height, width, 4), dtype=np.uint8)
    for index, value in enumerate(categories):
        color = (np.array(colormaps["tab20"](index % 20 / 20)[:3]) * 255).astype(np.uint8)
        rgba[values == value, :3] = color
    rgba[valid, 3] = 190
    return rgba, [[south, west], [north, east]]


def category_legend(folder: Path, slope_threshold: float) -> None:
    """Show the raster colors and their category meanings below the map."""
    rows = attribute_rows(folder / "hrus.shp")
    labels = {
        "landuse_aligned.tif": {row["LANDUSE"]: row["LUSE_CODE"] for row in rows},
        "soil_aligned.tif": {row["SOIL"]: row["SOIL_NAME"] for row in rows},
        "slope_class.tif": {1: f"below {slope_threshold:g}%", 2: f"{slope_threshold:g}% or above"},
    }
    with st.expander("Overlay legend"):
        for filename, title in (("landuse_aligned.tif", "Land use"),
                                ("soil_aligned.tif", "Soil"),
                                ("slope_class.tif", "Slope classes")):
            with rasterio.open(folder / filename) as source:
                categories = np.unique(source.read(1, masked=True).compressed())
            st.markdown(f"**{title}**")
            for index, value in enumerate(categories):
                label = html.escape(str(labels[filename].get(int(value)) or ""))
                st.markdown(
                    f'<span class="legend-swatch legend-color-{index % 20}" aria-hidden="true"></span> '
                    f'{int(value)} {label}', unsafe_allow_html=True,
                )


def add_outlet_picker(map_view: folium.Map) -> None:
    """Send a map location to Streamlit only when the user confirms it."""
    map_view.on(contextmenu=JsCode("""
        function(event) {
            const map = event.target;
            const {lat, lng} = event.latlng;
            const content = document.createElement('div');
            content.className = 'swat-outlet-picker';
            const title = document.createElement('strong');
            title.textContent = 'Select outlet';
            const coordinates = document.createElement('p');
            coordinates.textContent = `${lat.toFixed(6)}, ${lng.toFixed(6)}`;
            const confirm = document.createElement('button');
            confirm.type = 'button';
            confirm.textContent = 'Select outlet here';
            confirm.addEventListener('click', () => {
                map.closePopup();
                // Use the Streamlit component channel, separate from ordinary map clicks.
                window.parent.postMessage({
                    isStreamlitMessage: true,
                    type: 'streamlit:setComponentValue',
                    dataType: 'json',
                    value: {outlet_candidate: {lat, lng}}
                }, '*');
            });
            content.append(title, coordinates, confirm);
            L.popup({className: 'swat-outlet-popup', minWidth: 216})
                .setLatLng(event.latlng).setContent(content).openOn(map);
        }
    """))


class BasinMapActions(MacroElement):
    """Attach edit controls after all GeoJSON layers and initial bounds are ready."""

    _template = Template(Path(__file__).with_name("basin_map.js").read_text(encoding="utf-8"))

    def __init__(self, mode: str, revision: str, view_id: str, receiving: list, can_split: bool,
                 bounds: list[list[float]] | None):
        super().__init__()
        self.options = dict(mode=mode, revision=revision, view=view_id,
                            receiving=receiving, canSplit=can_split, bounds=bounds)


def make_map(bounds: list[list[float]] | None, result_folder: Path | None,
             selected: tuple[float, float] | None,
             elevation_layer: tuple[np.ndarray, list[list[float]], tuple[float, float]] | None = None,
             hru_folder: Path | None = None,
             river_lines: list | None = None,
             selected_basins: tuple[int, ...] = (), split_network: Path | None = None,
             merging: bool = False, fit_extent: bool = True, *,
             show_all_rivers: bool = True) -> folium.Map:
    center_lat = (bounds[0][0] + bounds[1][0]) / 2 if bounds else 0.0
    center_lon = (bounds[0][1] + bounds[1][1]) / 2 if bounds else 0.0
    map_view = folium.Map(location=[center_lat, center_lon], zoom_start=11 if bounds else 2,
                          tiles=None, control_scale=True, prefer_canvas=True)
    folium.TileLayer(
        tiles="https://server.arcgisonline.com/ArcGIS/rest/services/World_Imagery/MapServer/tile/{z}/{y}/{x}",
        attr="Tiles (c) Esri and contributors", name="Satellite imagery", overlay=False,
        control=True, show=True,
    ).add_to(map_view)
    folium.TileLayer("OpenStreetMap", name="OpenStreetMap", overlay=False,
                     control=True, show=False).add_to(map_view)
    if elevation_layer is not None:
        image, image_bounds, _ = elevation_layer
        folium.raster_layers.ImageOverlay(
            image=image, bounds=image_bounds, name="Elevation", opacity=0.72,
            show=True, interactive=False,
        ).add_to(map_view)
    if bounds:
        dem_extent = folium.FeatureGroup(name="Study area", overlay=True, show=False)
        folium.Rectangle(bounds=bounds, color="#f59e0b", weight=2, fill=False,
                         tooltip="Study area").add_to(dem_extent)
        dem_extent.add_to(map_view)
    if result_folder and (result_folder / "subs1.shp").exists() and (result_folder / "riv1.shp").exists():
        polygons = shapefile_geojson(result_folder / "subs1.shp")
        folium.GeoJson(
            polygons, name="Subbasins", style_function=lambda feature: (
                {"color": "#ffffff", "weight": 3, "fillColor": "#f97316", "fillOpacity": 0.55}
                if feature["properties"]["Subbasin"] in selected_basins else
                {"color": "#facc15", "weight": 1.5, "fillColor": "#38bdf8", "fillOpacity": 0.18}),
            highlight_function=None if merging else lambda _: {"color": "#ffffff", "weight": 3, "fillOpacity": 0.35},
            tooltip=folium.GeoJsonTooltip(fields=["Subbasin", "Area"],
                                          aliases=["Subbasin", "Area (ha)"], localize=True),
        ).add_to(map_view)
        if split_network:
            folium.GeoJson(shapefile_geojson(split_network), name="Original channels",
                           style_function=lambda _: {"color": "#0ea5e9", "weight": 3},
                           interactive=False).add_to(map_view)
        folium.GeoJson(
            shapefile_geojson(result_folder / "riv1.shp"), name="Selected rivers",
            interactive=not merging,
            style_function=lambda _: {"color": "#0ea5e9", "weight": 3},
            tooltip=folium.GeoJsonTooltip(fields=["Subbasin", "SubbasinR", "Len2"],
                                          aliases=["Reach subbasin", "Downstream subbasin", "Length (m)"], localize=True),
        ).add_to(map_view)
    if hru_folder and (hru_folder / "hrus.shp").exists():
        for filename, name in (("landuse_aligned.tif", "Land use"),
                               ("soil_aligned.tif", "Soil"),
                               ("slope_class.tif", "Slope classes")):
            path = hru_folder / filename
            pixels, image_bounds = category_overlay(str(path.resolve()), path.stat().st_mtime_ns)
            folium.raster_layers.ImageOverlay(
                image=pixels, bounds=image_bounds, name=name, opacity=0.75,
                show=False, interactive=False,
            ).add_to(map_view)
        folium.GeoJson(
            shapefile_geojson(hru_folder / "hrus.shp"), name="HRUs",
            style_function=lambda feature: {
                "color": "#334155", "weight": 0.6, "fillColor": "#a78bfa", "fillOpacity": 0.35},
            highlight_function=lambda _: {"color": "#ffffff", "weight": 2, "fillOpacity": 0.55},
            tooltip=folium.GeoJsonTooltip(
                fields=["HRU_ID", "Subbasin", "LUSE_CODE", "SOIL_NAME", "SLOPECLS", "AREA_HA"],
                aliases=["HRU", "Subbasin", "Land use", "Soil", "Slope class", "Area (ha)"],
                localize=True),
            show=True,
        ).add_to(map_view)
    if river_lines:
        river_network = folium.FeatureGroup(name="All rivers", overlay=True, show=show_all_rivers).add_to(map_view)
        # Leaflet accepts separate segments in one polyline without joining their endpoints.
        folium.PolyLine(river_lines, color="#00cfff", weight=3, interactive=False).add_to(river_network)
    if selected:
        folium.Marker([selected[0], selected[1]], tooltip="Selected outlet",
                      icon=folium.Icon(color="red", icon="star")).add_to(map_view)
    folium.LayerControl(collapsed=False).add_to(map_view)
    compact_map_controls(map_view)
    if bounds and fit_extent:
        map_view.fit_bounds(bounds)
    return map_view




