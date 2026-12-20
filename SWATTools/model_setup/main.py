"""Run DEM delineation, land-use/soil/slope overlay and SWAT 2012 generation.

By default, inputs come from the bundled JSON configuration. Select a different
configuration with ``--config``; relative input paths are resolved beside that
file. No example TxtInOut model is used as a parameter source.
"""

from __future__ import annotations

import argparse
import json
import shutil
import tempfile
from dataclasses import replace
from datetime import date
from pathlib import Path

import numpy as np
import rasterio
from pyproj import Transformer
from rasterio.mask import mask as mask_raster
from shapely.geometry import box, mapping
from shapely.ops import transform as transform_geometry

from .delineate import delineate
from .hru_overlay import create_hru_overlay
from .namelist import PATH_FIELDS, load_config
from .swat2012_writer import write_txtinout
from .weather import download_hyras_data, extract_subbasin_weather
from SWATTools.compile_model.executable import make_executable
from SWATTools.config import DEFAULT_CONFIG


PACKAGE_CONFIG = DEFAULT_CONFIG


def crop_dem_to_aoi(
    dem: Path,
    output: Path,
    latitude_min_max: tuple[float, float],
    longitude_min_max: tuple[float, float],
) -> Path:
    """Crop to the overlap with the requested bounds, or use the DEM if disjoint."""
    with rasterio.open(dem) as source:
        if source.count != 1 or source.crs is None or source.crs.is_geographic:
            raise ValueError("DEM must be a single-band raster in a projected CRS")
        if source.crs.linear_units.lower() not in ("metre", "metres", "meter", "meters", "m"):
            raise ValueError("DEM CRS units must be metres")
        aoi_wgs84 = box(
            longitude_min_max[0], latitude_min_max[0],
            longitude_min_max[1], latitude_min_max[1],
        )
        project = Transformer.from_crs("EPSG:4326", source.crs, always_xy=True)
        geographic = Transformer.from_crs(source.crs, "EPSG:4326", always_xy=True)
        dem_bounds = geographic.transform_bounds(*source.bounds, densify_pts=21)
        clipped = aoi_wgs84.intersection(box(*dem_bounds))
        # The geographic envelope can include corners outside the projected raster.
        projected_aoi = transform_geometry(project.transform, clipped).intersection(box(*source.bounds))
        if projected_aoi.area > 0:
            pixels, transform = mask_raster(
                source, [mapping(projected_aoi)], crop=True, indexes=1, filled=False,
            )
        else:
            pixels = source.read(1, masked=True)
            transform = source.transform
        pixels = np.ma.asarray(pixels).astype("float32").filled(np.nan)
        if not np.isfinite(pixels).any():
            raise ValueError("Configured latitude/longitude AOI contains no valid DEM cells")
        profile = source.profile.copy()
        profile.update(
            driver="GTiff", width=pixels.shape[1], height=pixels.shape[0],
            count=1, dtype="float32", nodata=np.nan, transform=transform,
            compress="deflate",
        )
    output.parent.mkdir(parents=True, exist_ok=True)
    with rasterio.open(output, "w", **profile) as destination:
        destination.write(pixels, 1)
    return output


def setup_model_from_config(
    config_file: str | Path = PACKAGE_CONFIG,
    *, output: str | Path | None = None,
) -> dict:
    """Prepare GIS, weather and TxtInOut from config.json and return its manifest.

    Reads the model_setup section. Relative configured paths are resolved beside
    the configuration file; output overrides its optional output directory.
    """
    config_path = Path(config_file).resolve()
    use_packaged_config = config_path == PACKAGE_CONFIG.resolve()
    inputs, settings = load_config(config_path, validate_weather=not use_packaged_config)
    weather_settings = settings["weather"]
    use_hyras = use_packaged_config or weather_settings["use_hyras"]
    start_year = weather_settings["start_year"]
    end_year = weather_settings["end_year"]
    if use_hyras:
        end_year = date.today().year if end_year is None else end_year
        start_year = end_year - 2 if start_year is None else start_year
        if start_year > end_year:
            raise ValueError("Weather start_year must be less than or equal to end_year")
    configured_output = settings["output"]
    if configured_output is not None and not configured_output.is_absolute():
        configured_output = config_path.parent / configured_output
    output = (Path(output).resolve() if output is not None else
              configured_output.resolve() if configured_output else
              Path(tempfile.mkdtemp(prefix="swat-")))
    if output.exists() and any(output.iterdir()):
        raise FileExistsError(f"Output directory is not empty: {output}")
    output.mkdir(parents=True, exist_ok=True)
    gis = output / "gis"
    source_dem = inputs.dem
    aoi_dem = crop_dem_to_aoi(
        source_dem, gis / "dem_aoi.tif",
        settings["latitude_min_max"], settings["longitude_min_max"],
    )
    inputs = replace(inputs, dem=aoi_dem)
    delineation = delineate(inputs.dem, inputs.outlet_lon, inputs.outlet_lat,
                            gis, inputs.subbasin_area_km2, inputs.snap_radius_m,
                            subbasin_outlets=inputs.subbasin_outlets)
    if use_hyras or use_packaged_config:
        weather = output / "weather"
        # The config's climate_data_dir is the source/cache for HYRAS NetCDFs;
        # station lists and extracted daily series belong to this run's output.
        weather_source = inputs.climate_data_dir
        if use_hyras:
            download_hyras_data(start=start_year, end=end_year, output_folder=weather_source)
        extract_subbasin_weather(
            gis / "subs1.shp", start_year=start_year, end_year=end_year,
            output_folder=weather, source_folder=weather_source,
        )
        inputs = replace(inputs,
                         precipitation_station_list=weather / "precipitation_list.txt",
                         temperature_station_list=weather / "temperature_min_max_list.txt",
                         climate_data_dir=weather)
    overlay = create_hru_overlay(inputs.dem, gis / "subbasins.tif",
                                 inputs.landuse, inputs.soil, gis,
                                 inputs.slope_threshold_percent,
                                 landuse_lookup=inputs.landuse_lookup,
                                 soil_lookup=inputs.soil_lookup)
    if overlay["unassigned_cells"]:
        raise ValueError(f"{overlay['unassigned_cells']} basin cells lack land use or soil data")
    txtinout = output / "TxtInOut"
    model = write_txtinout(inputs, gis, txtinout)
    make_executable(shutil.copy2(inputs.swat_executable, txtinout / "swat.exe"))
    manifest = {"delineation": delineation, "overlay": overlay, "txtinout": model,
                "config": str(config_path), "namelist": str(inputs.namelist),
                "input_files": {field: str(getattr(inputs, field)) for field in PATH_FIELDS},
                "weather": {"use_hyras": use_hyras, "start_year": start_year,
                            "end_year": end_year},
                "source_dem": str(source_dem),
                "area_of_interest": {
                    "latitude_min_max": settings["latitude_min_max"],
                    "longitude_min_max": settings["longitude_min_max"],
                },
                "gis": str(gis), "model": str(txtinout)}
    (output / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return manifest


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=PACKAGE_CONFIG,
                        help="JSON configuration for all workflow inputs (default: packaged data)")
    parser.add_argument("--output", type=Path, help="New output directory (default: temporary folder)")
    args = parser.parse_args()
    print(json.dumps(setup_model_from_config(args.config, output=args.output), indent=2))


if __name__ == "__main__":
    main()
