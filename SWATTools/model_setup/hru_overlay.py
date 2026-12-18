"""Overlay land use, soil, and two DEM-slope classes on delineated subbasins.

Each unique (subbasin, land-use ID, soil ID, slope class) becomes one potential
HRU. This is a full, unfiltered spatial inventory; it does not apply QSWAT's
HRU area thresholds or write a runnable SWAT TextInOut.
"""

from __future__ import annotations

import csv
from pathlib import Path

import fiona
import numpy as np
import rasterio
from rasterio.features import shapes
from rasterio.warp import Resampling, reproject
from shapely.geometry import mapping, shape
from shapely.ops import unary_union


HRU_SCHEMA = {"geometry": "Polygon", "properties": {
    "HRU_ID": "int32:9", "Subbasin": "int32:9", "LANDUSE": "int32:9",
    "SOIL": "int32:9", "SLOPECLS": "int32:9", "SLOPEMIN": "float:16.5",
    "SLOPEMAX": "float:16.5", "AREA_HA": "float:20.6",
    "PCT_SUB": "float:16.5", "LUSE_CODE": "str:20", "SOIL_NAME": "str:80",
}}


def read_lookup(path: Path, id_field: str, label_field: str) -> dict[int, str]:
    """Read an optional category lookup; later rows override duplicate IDs."""
    if not path.exists():
        return {}
    result = {}
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        if not {id_field, label_field} <= set(reader.fieldnames or []):
            raise ValueError(f"{path} needs columns {id_field} and {label_field}")
        for row in reader:
            category = int(row[id_field])
            result[category] = row[label_field].strip()
    return result


def align_categories(path: Path, profile: dict) -> np.ndarray:
    """Nearest-neighbor resample an integer category raster onto the DEM grid."""
    destination = np.full((profile["height"], profile["width"]), np.nan, dtype=np.float64)
    with rasterio.open(path) as source:
        if source.count != 1 or source.crs is None:
            raise ValueError(f"Category raster must have one band and a CRS: {path}")
        reproject(
            source=rasterio.band(source, 1), destination=destination,
            src_transform=source.transform, src_crs=source.crs,
            src_nodata=source.nodata, dst_transform=profile["transform"],
            dst_crs=profile["crs"], dst_nodata=np.nan,
            resampling=Resampling.nearest,
        )
    finite = np.isfinite(destination)
    if np.any(finite & (destination != np.floor(destination))):
        raise ValueError(f"Category raster has noninteger values: {path}")
    return destination


def slope_percent(elevation: np.ndarray, valid: np.ndarray, dx: float, dy: float) -> np.ndarray:
    """Compute rise/run percent using central or one-sided grid differences."""
    center = np.where(valid, elevation, 0.0)
    left = np.pad(center[:, :-1], ((0, 0), (1, 0)))
    right = np.pad(center[:, 1:], ((0, 0), (0, 1)))
    above = np.pad(center[:-1, :], ((1, 0), (0, 0)))
    below = np.pad(center[1:, :], ((0, 1), (0, 0)))
    left_ok = np.pad(valid[:, :-1], ((0, 0), (1, 0)))
    right_ok = np.pad(valid[:, 1:], ((0, 0), (0, 1)))
    above_ok = np.pad(valid[:-1, :], ((1, 0), (0, 0)))
    below_ok = np.pad(valid[1:, :], ((0, 1), (0, 0)))
    gx = (np.where(right_ok, right, center) - np.where(left_ok, left, center)) / (dx * np.maximum(1, left_ok.astype(int) + right_ok.astype(int)))
    gy = (np.where(below_ok, below, center) - np.where(above_ok, above, center)) / (dy * np.maximum(1, above_ok.astype(int) + below_ok.astype(int)))
    return np.where(valid, np.hypot(gx, gy) * 100.0, np.nan)


def create_hru_overlay(dem: Path, subbasins: Path, landuse: Path, soil: Path,
                       output: Path, slope_threshold_percent: float = 10.0,
                       *, landuse_lookup: Path | None = None,
                       soil_lookup: Path | None = None) -> dict:
    """Write aligned thematic rasters, full-HRU polygons, and an HRU CSV.

    Inputs are the DEM, ``subbasins.tif`` from ``delineate()``, and categorical
    land-use/soil rasters. Optional lookup paths override the conventional
    CSV files beside those rasters. The slope classes are 1: below threshold, 2: at or
    above threshold. Raster cells with missing land use or soil are excluded;
    ``unassigned_cells`` reports how many basin cells were excluded.
    """
    if not np.isfinite(slope_threshold_percent) or slope_threshold_percent <= 0:
        raise ValueError("Slope threshold must be a positive finite percent")
    with rasterio.open(dem) as source:
        if source.count != 1 or source.crs is None or source.crs.is_geographic:
            raise ValueError("DEM must be one band in a projected CRS")
        elevation = source.read(1, masked=True)
        profile = source.profile.copy()
        dx, dy = abs(source.transform.a), abs(source.transform.e)
    if profile["transform"].b or profile["transform"].d:
        raise ValueError("Rotated DEM grids are unsupported")
    with rasterio.open(subbasins) as source:
        if (source.count != 1 or source.shape != elevation.shape or
                source.transform != profile["transform"] or source.crs != profile["crs"]):
            raise ValueError("Subbasin raster does not match the DEM grid and CRS")
        sub = source.read(1)
    if not np.any(sub > 0):
        raise ValueError("Subbasin raster contains no basin cells")
    land = align_categories(landuse, profile)
    soils = align_categories(soil, profile)
    valid_dem = ~np.ma.getmaskarray(elevation) & np.isfinite(elevation.data)
    basin = (sub > 0) & valid_dem
    included = basin & np.isfinite(land) & np.isfinite(soils)
    if not np.any(included):
        raise ValueError("No basin cells overlap valid land-use and soil data")
    if np.any(np.abs(land[included]) > 2_147_483_647) or np.any(np.abs(soils[included]) > 2_147_483_647):
        raise ValueError("Land-use and soil IDs must fit signed 32-bit integers")
    slope = slope_percent(elevation.astype(float).filled(np.nan), valid_dem, dx, dy)
    slope_class = np.zeros(sub.shape, dtype=np.int16)
    slope_class[included] = np.where(slope[included] < slope_threshold_percent, 1, 2)

    category_rows = np.column_stack((sub[included], land[included], soils[included], slope_class[included])).astype(np.int32)
    combinations, inverse, counts = np.unique(category_rows, axis=0, return_inverse=True, return_counts=True)
    mean_slopes = np.bincount(inverse, weights=slope[included]) / counts
    hru = np.zeros(sub.shape, dtype=np.int32)
    hru[included] = inverse + 1
    area_per_cell_ha = dx * dy / 10_000
    basin_counts = dict(zip(*np.unique(sub[basin], return_counts=True)))
    land_names = read_lookup(landuse_lookup or landuse.parent / "user_landuse_lookup.csv",
                             "LANDUSE_ID", "SWAT_CODE")
    soil_names = read_lookup(soil_lookup or soil.parent / "user_soil_lookup.csv",
                             "SOIL_ID", "SNAM")
    rows = []
    for index, (basin_id, land_id, soil_id, slope_id) in enumerate(combinations, 1):
        count = int(counts[index - 1])
        rows.append({
            "HRU_ID": index, "Subbasin": int(basin_id), "LANDUSE": int(land_id),
            "SOIL": int(soil_id), "SLOPECLS": int(slope_id),
            "SLOPEMIN": 0.0 if slope_id == 1 else float(slope_threshold_percent),
            "SLOPEMAX": float(slope_threshold_percent) if slope_id == 1 else 9999.0,
            "AREA_HA": count * area_per_cell_ha,
            "PCT_SUB": count / int(basin_counts[basin_id]) * 100,
            "LUSE_CODE": land_names.get(int(land_id), ""),
            "SOIL_NAME": soil_names.get(int(soil_id), ""),
            "CELLS": count, "MEAN_SLOPE": float(mean_slopes[index - 1]),
        })

    output.mkdir(parents=True, exist_ok=True)
    def write_raster(name: str, values: np.ndarray, dtype: str, nodata) -> None:
        raster_profile = profile.copy()
        raster_profile.update(driver="GTiff", count=1, dtype=dtype, nodata=nodata, compress="deflate")
        with rasterio.open(output / name, "w", **raster_profile) as sink:
            sink.write(values.astype(dtype), 1)

    land_grid = np.full(sub.shape, -1, dtype=np.int32)
    soil_grid = np.full(sub.shape, -1, dtype=np.int32)
    land_grid[included] = land[included].astype(np.int32)
    soil_grid[included] = soils[included].astype(np.int32)
    write_raster("landuse_aligned.tif", land_grid, "int32", -1)
    write_raster("soil_aligned.tif", soil_grid, "int32", -1)
    write_raster("slope_percent.tif", np.where(included, slope, np.nan), "float32", np.nan)
    write_raster("slope_class.tif", slope_class, "int16", 0)
    write_raster("hrus.tif", hru, "int32", 0)

    with (output / "hrus.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    geometries = {}
    for geometry, value in shapes(hru, mask=included, transform=profile["transform"]):
        geometries.setdefault(int(value), []).append(shape(geometry))
    with fiona.open(output / "hrus.shp", "w", driver="ESRI Shapefile",
                    schema=HRU_SCHEMA, crs_wkt=profile["crs"].to_wkt()) as sink:
        for row in rows:
            sink.write({"geometry": mapping(unary_union(geometries[row["HRU_ID"]])),
                        "properties": {key: row[key] for key in HRU_SCHEMA["properties"]}})
    return {"hrus": len(rows), "included_cells": int(included.sum()),
            "unassigned_cells": int(basin.sum() - included.sum()),
            "slope_threshold_percent": float(slope_threshold_percent)}
