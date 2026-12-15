"""Shared GUI workflow, raster cropping, and path-selection helpers."""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from uuid import uuid4

import numpy as np
import rasterio
import streamlit as st
from pyproj import Transformer
from rasterio.mask import mask
from shapely.geometry import mapping, shape
from shapely.ops import transform as transform_geometry
from SWATTools.model_setup.delineate import accumulate_and_upstream, fill_and_route


def is_hosted_streamlit() -> bool:
    """Whether users need a browser download to retrieve server-side output."""
    if os.environ.get("SWAT_GUI_LOCAL") == "1":
        return False
    return not (sys.platform.startswith("linux") and
                (os.environ.get("DISPLAY") or os.environ.get("WAYLAND_DISPLAY")))


def compute_drainage_preview(dem: Path, area: float):
    """Trace thresholded D8 channels using the same grid and rules as delineation."""
    with rasterio.open(dem) as src:
        grid = src.read(1, masked=True)
        valid = ~np.ma.getmaskarray(grid)
        dx, dy = src.res
        route = fill_and_route(grid.astype(float).filled(np.nan), valid, dx, dy)
        accumulation, _, _ = accumulate_and_upstream(route, valid)
        cells = np.flatnonzero(valid.ravel() & (accumulation >= max(1, np.ceil(area * 1e6 / (dx * dy)))))
        rows, cols = np.divmod(cells, src.width)
        x, y = src.transform * (cols + 0.5, rows + 0.5)
        project = Transformer.from_crs(src.crs, "EPSG:4326", always_xy=True)
        lon, lat = project.transform(x, y)
        coords = np.column_stack((lat, lon))
        targets = route[cells]
        linked = targets >= 0
        ends = np.searchsorted(cells, targets[linked])
        lines = np.stack((coords[linked], coords[ends]), axis=1).tolist()
        visible = linked.copy()
        visible[ends] = True
        return lines, coords[visible], x[visible], y[visible], src.crs, max(dx, dy)


def extract_area(source_path: Path, geometry: dict, output: Path) -> Path:
    """Crop a WGS84 selection on the source pixel grid; leave the source untouched."""
    with rasterio.open(source_path) as source:
        if source.count != 1 or not source.crs or source.crs.is_geographic or source.crs.linear_units != "metre":
            raise ValueError("Choose a single-band DEM projected in metres.")
        project = Transformer.from_crs("EPSG:4326", source.crs, always_xy=True)
        region = transform_geometry(project.transform, shape(geometry))
        pixels, affine = mask(source, [mapping(region)], crop=True, indexes=1, filled=False)
        pixels = pixels.astype("float32").filled(np.nan)
        if not np.isfinite(pixels).any():
            raise ValueError("No terrain in this area. Draw a rectangle over DEM coverage.")
        output.mkdir(parents=True, exist_ok=True)
        target = output / f"dem_aoi_{uuid4().hex[:10]}.tif"
        with rasterio.open(target, "w", driver="GTiff", width=pixels.shape[1], height=pixels.shape[0],
                           count=1, dtype="float32", nodata=np.nan, crs=source.crs,
                           transform=affine, compress="deflate") as dest:
            dest.write(pixels, 1)
    return target


def reset_area() -> None:
    for key in ("active_dem", "outlet", "outlet_lat", "outlet_lon", "result_folder",
                "result_dem", "hru_folder", "model_folder", "run_result", "last_map_click",
                "network_created", "network_signature", "drainage_preview",
                "drainage_preview_request", "study_drawings", "study_map_seed",
                "aoi_coordinates"):
        st.session_state.pop(key, None)


def choose_path(directory: bool, raster_name: str = "DEM", file_filter: str | None = None,
                *, target_key: str, selected_key: str | None = None) -> str:
    """Use a desktop picker locally, or a browser picker on headless servers."""
    initial = Path(st.session_state.get(target_key) or Path.cwd()).expanduser()
    if not initial.is_dir():
        initial = initial.parent
    initial = initial.resolve()
    if sys.platform == "win32" and os.environ.get("SWAT_GUI_LOCAL") == "1":
        dialog = ("FolderBrowserDialog" if directory else "OpenFileDialog")
        script = (
            "Add-Type -AssemblyName System.Windows.Forms; "
            f"$picker = New-Object System.Windows.Forms.{dialog}; "
            + ("$picker.SelectedPath = $env:SWAT_PICKER_INITIAL_DIRECTORY; "
               if directory else
               "$picker.InitialDirectory = $env:SWAT_PICKER_INITIAL_DIRECTORY; "
               "$picker.Filter = $env:SWAT_PICKER_FILTER; ")
            + "if ($picker.ShowDialog() -eq 'OK') { "
            + f"Write-Output $picker.{'SelectedPath' if directory else 'FileName'} }}"
        )
        picker_env = os.environ.copy()
        picker_env["SWAT_PICKER_INITIAL_DIRECTORY"] = str(initial)
        picker_env["SWAT_PICKER_FILTER"] = file_filter or "All files (*.*)|*.*"
        try:
            result = subprocess.run(
                ["powershell.exe", "-NoProfile", "-STA", "-Command", script],
                capture_output=True, text=True, check=True,
                env=picker_env,
                creationflags=subprocess.CREATE_NO_WINDOW,
            )
            return result.stdout.strip()
        except (OSError, subprocess.CalledProcessError):
            pass
    elif sys.platform.startswith("linux") and (os.environ.get("DISPLAY") or os.environ.get("WAYLAND_DISPLAY")):
        zenity = shutil.which("zenity")
        if zenity:
            command = [zenity, "--file-selection"]
            if directory:
                command.append("--directory")
            command.extend(["--filename", str(initial)])
            if file_filter and not directory:
                parts = file_filter.split("|")
                if len(parts) > 1:
                    patterns = " ".join(parts[1].split(";"))
                    command.extend(["--file-filter", f"{parts[0]} | {patterns}"])
            try:
                result = subprocess.run(command, capture_output=True, text=True, check=False)
                return result.stdout.strip() if result.returncode == 0 else ""
            except OSError:
                pass
    st.session_state["_path_browser_directory"] = str(initial)
    path_browser(directory, raster_name, file_filter, target_key, selected_key)
    return ""


@st.dialog("Select server path")
def path_browser(directory: bool, raster_name: str, file_filter: str | None,
                 target_key: str, selected_key: str | None = None) -> None:
    """Upload a browser file or browse files already present on the server."""
    import fnmatch

    st.caption("Paths refer to the computer hosting this app, not the browser's computer.")
    if not directory:
        patterns = (file_filter.split("|")[1].split(";") if file_filter else
                    ["*.tif", "*.tiff", "hdr.adf"])
        extensions = [pattern.removeprefix("*.") for pattern in patterns
                      if pattern.startswith("*.") and pattern != "*.*"]
        uploaded = st.file_uploader(
            f"Upload {raster_name} from your computer",
            type=extensions or None,
            key=f"_upload_{target_key}",
        )
        if uploaded is not None and st.button("Use uploaded file", type="primary"):
            upload_root = Path(st.session_state.get("output_path") or tempfile.gettempdir()) / "uploads"
            upload_root.mkdir(parents=True, exist_ok=True)
            target = upload_root / f"{uuid4().hex[:8]}_{Path(uploaded.name).name}"
            with target.open("wb") as destination:
                shutil.copyfileobj(uploaded, destination)
            pending_selection = (target_key, str(target.resolve()))
            if selected_key:
                pending_selection += (selected_key,)
            st.session_state["_pending_path_selection"] = pending_selection
            st.rerun()
        st.caption("Or select a file that already exists on the server:")
    current = Path(st.session_state["_path_browser_directory"])
    entered = st.text_input("Server directory", value=str(current), key=f"_browse_path_{current}")
    if st.button("Open directory"):
        candidate = Path(entered).expanduser().resolve()
        if candidate.is_dir():
            st.session_state["_path_browser_directory"] = str(candidate)
            st.rerun(scope="fragment")
        else:
            st.error("This directory does not exist on the server.")
    try:
        children = sorted(current.iterdir(), key=lambda p: p.name.casefold())
        folders = [p for p in children if p.is_dir()]
    except OSError as error:
        st.error(f"Cannot browse this directory: {error}")
        folders = []
        children = []
    if st.button("Parent directory"):
        st.session_state["_path_browser_directory"] = str(current.parent)
        st.rerun(scope="fragment")
    folder = st.selectbox("Subfolders", folders, index=None, format_func=lambda p: p.name,
                          key=f"_browse_folders_{current}")
    if st.button("Open selected folder", disabled=folder is None):
        st.session_state["_path_browser_directory"] = str(folder)
        st.rerun(scope="fragment")
    selected = current if directory else None
    if not directory:
        patterns = (file_filter.split("|")[1].split(";") if file_filter else
                    ["*.tif", "*.tiff", "hdr.adf"])
        files = [p for p in children if p.is_file() and
                 any(fnmatch.fnmatch(p.name.lower(), pattern.lower()) for pattern in patterns)]
        selected = st.selectbox(raster_name, files, index=None, format_func=lambda p: p.name,
                                key=f"_browse_files_{current}")
    if st.button("Use this folder" if directory else "Use selected file",
                 disabled=selected is None, type="primary"):
        selected = Path(selected)
        if not directory and selected.suffix.lower() == ".adf":
            selected = dem_dataset_path(selected)
        pending_selection = (target_key, str(selected.resolve()))
        if selected_key:
            pending_selection += (selected_key,)
        st.session_state["_pending_path_selection"] = pending_selection
        st.rerun()
    if st.button("Cancel"):
        st.rerun()

def dem_dataset_path(selected: Path) -> Path:
    """Turn an Arc/Info GRID component into its raster dataset directory."""
    if selected.suffix.lower() == ".adf":
        grid = selected.parent
        if not (grid / "hdr.adf").is_file():
            raise ValueError("The selected .adf file is not inside an Arc/Info GRID folder (hdr.adf missing)")
        return grid
    return selected
