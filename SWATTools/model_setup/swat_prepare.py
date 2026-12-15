"""Headless watershed, subbasin and HRU inventory for a future SWAT writer."""

from __future__ import annotations

import argparse
import csv
import json
import struct
from collections import Counter
from pathlib import Path


def parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("dem", "landuse", "soil", "stations", "output"):
        p.add_argument("--" + name, type=Path, required=True)
    p.add_argument("--slope", type=Path, help="Slope raster in percent; derived from DEM otherwise")
    p.add_argument("--outlet-lon", type=float)
    p.add_argument("--outlet-lat", type=float)
    p.add_argument("--outlet-shp", type=Path, help="Single-point outlet shapefile (example dataset)")
    p.add_argument("--snap-radius", type=int, default=5, help="Outlet search radius in cells")
    p.add_argument("--stream-threshold", type=int, default=1000, help="Contributing cells")
    p.add_argument("--slope-breaks", default="2,5,10", help="Ascending percent-slope boundaries")
    return p


def write_csv(path: Path, fields: list[str], rows: list[dict]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def run(args: argparse.Namespace) -> None:
    try:
        import numpy as np
        import rasterio
        from pyproj import Transformer
        from pysheds.grid import Grid
    except ImportError as exc:
        raise SystemExit(f"Missing GIS dependency: {exc}. Install Python/requirements.txt") from exc

    if args.stream_threshold < 1 or args.snap_radius < 0:
        raise ValueError("stream-threshold must be positive and snap-radius nonnegative")
    breaks = [float(v) for v in args.slope_breaks.split(",") if v.strip()]
    if not breaks or any(v < 0 for v in breaks) or breaks != sorted(set(breaks)):
        raise ValueError("slope-breaks must be unique, ascending, nonnegative values")
    if args.outlet_shp and (args.outlet_lon is not None or args.outlet_lat is not None):
        raise ValueError("Use either --outlet-shp or outlet longitude/latitude")
    if not args.outlet_shp and (args.outlet_lon is None or args.outlet_lat is None):
        raise ValueError("Provide --outlet-shp or both --outlet-lon and --outlet-lat")
    if not args.outlet_shp and not (-180 <= args.outlet_lon <= 180 and -90 <= args.outlet_lat <= 90):
        raise ValueError("Outlet longitude/latitude outside WGS84 range")

    with rasterio.open(args.dem) as src:
        if src.crs is None or src.crs.is_geographic:
            raise ValueError("DEM must use a projected CRS with metre units")
        if src.crs.linear_units.lower() not in ("metre", "metres", "meter", "meters", "m"):
            raise ValueError("DEM CRS linear units must be metres")
        if src.transform.b != 0 or src.transform.d != 0:
            raise ValueError("Rotated rasters are unsupported")
        profile = src.profile.copy()
        transform = src.transform
        dem = src.read(1, masked=True)
        crs = src.crs
        shape = src.shape
        dx, dy = abs(transform.a), abs(transform.e)

    def aligned(path: Path):
        from rasterio.enums import Resampling
        from rasterio.vrt import WarpedVRT
        print(f"Reading {path}", flush=True)
        with rasterio.open(path) as src:
            if src.count != 1 or src.crs is None:
                raise ValueError(f"Raster needs one band and a CRS: {path}")
            if src.shape == shape and src.transform == transform and src.crs == crs:
                return src.read(1, masked=True)
            with WarpedVRT(src, crs=crs, transform=transform, width=shape[1],
                           height=shape[0], resampling=Resampling.nearest,
                           nodata=-9999) as vrt:
                return vrt.read(1, masked=True)

    landuse, soil = aligned(args.landuse), aligned(args.soil)
    print("Aligned categorical rasters", flush=True)
    slope = aligned(args.slope) if args.slope else None
    valid = ~np.ma.getmaskarray(dem) & ~np.ma.getmaskarray(landuse) & ~np.ma.getmaskarray(soil)
    if slope is not None:
        valid &= ~np.ma.getmaskarray(slope)
    if not np.any(valid):
        raise ValueError("No cells have DEM, land-use, and soil data")
    for name, data in (("landuse", landuse), ("soil", soil)):
        values = np.asarray(data)[valid]
        if not np.all(np.isfinite(values)) or not np.all(values == np.floor(values)):
            raise ValueError(f"{name} values must be finite integer category IDs")

    with args.stations.open(newline="", encoding="utf-8-sig") as handle:
        stations = []
        for source in csv.DictReader(handle):
            upper = {key.upper(): value for key, value in source.items()}
            stations.append(dict(id=upper.get("ID", ""),
                                 latitude=upper.get("LATITUDE", upper.get("LAT", "")),
                                 longitude=upper.get("LONGITUDE", upper.get("LONG", ""))))
    if not stations or any(not {"id", "latitude", "longitude"} <= row.keys() for row in stations):
        raise ValueError("stations CSV requires id,latitude,longitude and at least one row")
    ids = [row["id"].strip() for row in stations]
    if any(not ident for ident in ids) or len(ids) != len(set(ids)):
        raise ValueError("Station IDs must be nonempty and unique")
    to_map = Transformer.from_crs("EPSG:4326", crs, always_xy=True)
    station_xy = []
    for row in stations:
        lat, lon = float(row["latitude"]), float(row["longitude"])
        if not (-90 <= lat <= 90 and -180 <= lon <= 180):
            raise ValueError(f"Invalid station coordinates: {row['id']}")
        station_xy.append(to_map.transform(lon, lat))

    # pysheds reads the raster metadata and performs depression filling and D8 routing.
    grid = Grid.from_raster(str(args.dem))
    raw = grid.read_raster(str(args.dem))
    print("Filling DEM depressions", flush=True)
    pitless = grid.fill_pits(raw)
    flooded = grid.fill_depressions(pitless)
    inflated = grid.resolve_flats(flooded)
    dirmap = (64, 128, 1, 2, 4, 8, 16, 32)
    fdir = grid.flowdir(inflated, dirmap=dirmap)
    print("Computing D8 accumulation", flush=True)
    acc = np.asarray(grid.accumulation(fdir, dirmap=dirmap))
    print("Delineating outlet basin", flush=True)
    if args.outlet_shp:
        # ESRI point shapefile: 100-byte header, 8-byte record header,
        # 4-byte little-endian shape type, then two little-endian doubles.
        from pyproj import CRS
        with args.outlet_shp.open("rb") as handle:
            handle.seek(100)
            header = handle.read(8)
            record = handle.read(20)
        if len(header) != 8 or len(record) != 20 or struct.unpack("<i", record[:4])[0] != 1:
            raise ValueError("outlet-shp must contain a point record")
        x, y = struct.unpack("<dd", record[4:20])
        outlet_crs = CRS.from_wkt(args.outlet_shp.with_suffix(".prj").read_text())
        x, y = Transformer.from_crs(outlet_crs, crs, always_xy=True).transform(x, y)
    else:
        x, y = to_map.transform(args.outlet_lon, args.outlet_lat)
    col, row = ~transform * (x, y)
    row, col = int(np.floor(row)), int(np.floor(col))
    r0, r1 = max(0, row - args.snap_radius), min(shape[0], row + args.snap_radius + 1)
    c0, c1 = max(0, col - args.snap_radius), min(shape[1], col + args.snap_radius + 1)
    if r0 >= r1 or c0 >= c1 or not np.any(valid[r0:r1, c0:c1]):
        raise ValueError("Outlet is outside the valid DEM/grid or snap radius")
    candidates = np.where(valid[r0:r1, c0:c1], acc[r0:r1, c0:c1], -1)
    dr, dc = np.unravel_index(np.argmax(candidates), candidates.shape)
    row, col = r0 + int(dr), c0 + int(dc)
    x, y = transform * (col + 0.5, row + 0.5)
    basin = np.asarray(grid.catchment(x=x, y=y, fdir=fdir, dirmap=dirmap, xytype="coordinate"), dtype=bool) & valid
    if not basin[row, col]:
        raise RuntimeError("Delineation did not include the snapped outlet")
    streams = (acc >= args.stream_threshold) & basin
    # Stream links begin at headwaters/junctions and end at the next junction/outlet.
    # pysheds' stream order raster is not a subbasin labeling, so use the stream
    # network's link IDs and route every basin cell to its first downstream link.
    # Assign unique IDs to links delimited by headwaters and junctions.
    offsets = {64: (-1, 0), 128: (-1, 1), 1: (0, 1), 2: (1, 1),
               4: (1, 0), 8: (1, -1), 16: (0, -1), 32: (-1, -1)}
    dirs = np.asarray(fdir)
    upstream = np.zeros(shape, dtype=np.int16)
    for rr, cc in np.argwhere(basin):
        step = offsets.get(int(dirs[rr, cc]))
        if step:
            nr, nc = rr + step[0], cc + step[1]
            if 0 <= nr < shape[0] and 0 <= nc < shape[1] and streams[rr, cc] and streams[nr, nc]:
                upstream[nr, nc] += 1
    sub = np.zeros(shape, dtype=np.int32)
    next_id = 0
    starts = np.argwhere(streams & (upstream != 1))
    for rr, cc in starts:
        if sub[rr, cc]:
            continue
        next_id += 1
        chain = []
        r, c = int(rr), int(cc)
        while streams[r, c] and not sub[r, c]:
            chain.append((r, c))
            step = offsets.get(int(dirs[r, c]))
            if not step:
                break
            nr, nc = r + step[0], c + step[1]
            if not (0 <= nr < shape[0] and 0 <= nc < shape[1] and streams[nr, nc]):
                break
            if upstream[nr, nc] > 1:
                break
            r, c = nr, nc
        for r, c in chain:
            sub[r, c] = next_id
    # Trace non-stream cells in the basin to their first downstream stream link.
    for rr, cc in np.argwhere(basin & ~streams):
        if sub[rr, cc]:
            continue
        chain = []
        r, c = int(rr), int(cc)
        seen = set()
        while basin[r, c] and not sub[r, c] and (r, c) not in seen:
            seen.add((r, c))
            chain.append((r, c))
            step = offsets.get(int(dirs[r, c]))
            if not step:
                break
            nr, nc = r + step[0], c + step[1]
            if not (0 <= nr < shape[0] and 0 <= nc < shape[1] and basin[nr, nc]):
                break
            r, c = nr, nc
        target = sub[r, c]
        for r, c in chain:
            sub[r, c] = target
    if np.any(basin & (sub == 0)):
        raise ValueError("Some basin cells do not drain to a stream; lower stream-threshold")

    if slope is None:
        gy, gx = np.gradient(np.asarray(dem.filled(np.nan), dtype=float), dy, dx)
        slope_values = np.hypot(gx, gy) * 100
    else:
        slope_values = np.asarray(slope)
    if np.any(~np.isfinite(slope_values[basin])) or np.any(slope_values[basin] < 0):
        raise ValueError("Slope contains missing, nonfinite, or negative basin values")
    classes = np.searchsorted(breaks, slope_values, side="right") + 1
    area_ha = dx * dy / 10000
    counts = Counter((int(sub[r, c]), int(landuse[r, c]), int(soil[r, c]), int(classes[r, c]))
                     for r, c in np.argwhere(basin))
    hru_rows = [dict(subbasin=s, landuse=l, soil=t, slope_class=k,
                     cells=n, area_ha=round(n * area_ha, 6))
                for (s, l, t, k), n in sorted(counts.items())]
    sub_rows = []
    for number in sorted(set(sub[basin])):
        cells = np.argwhere(sub == number)
        center_r, center_c = cells.mean(axis=0)
        cx, cy = transform * (center_c + 0.5, center_r + 0.5)
        nearest = min(range(len(stations)), key=lambda i: (station_xy[i][0] - cx) ** 2 + (station_xy[i][1] - cy) ** 2)
        sub_rows.append(dict(subbasin=int(number), cells=len(cells), area_ha=round(len(cells) * area_ha, 6),
                             station_id=ids[nearest]))

    args.output.mkdir(parents=True, exist_ok=True)
    def raster(name: str, data, nodata: int) -> None:
        p = profile.copy()
        p.update(dtype="int32", count=1, nodata=nodata, compress="deflate")
        with rasterio.open(args.output / name, "w", **p) as dst:
            dst.write(np.asarray(data, dtype=np.int32), 1)
    raster("basin.tif", basin.astype("int32"), 0)
    raster("subbasins.tif", sub, 0)
    raster("streams.tif", streams.astype("int32"), 0)
    write_csv(args.output / "hrus.csv", ["subbasin", "landuse", "soil", "slope_class", "cells", "area_ha"], hru_rows)
    write_csv(args.output / "subbasins.csv", ["subbasin", "cells", "area_ha", "station_id"], sub_rows)
    write_csv(args.output / "stations.csv", ["id", "latitude", "longitude"], stations)
    (args.output / "manifest.json").write_text(json.dumps({
        "status": "preprocessing_only_not_runnable_swat_input",
        "crs": str(crs), "outlet_snapped_row_col": [row, col],
        "subbasins": len(sub_rows), "hrus": len(hru_rows),
        "slope_breaks_percent": breaks, "stream_threshold_cells": args.stream_threshold,
    }, indent=2), encoding="utf-8")
    print(f"Prepared {len(sub_rows)} subbasins and {len(hru_rows)} HRUs in {args.output}")


def cli() -> None:
    """Console-script entry point for the inventory-only workflow."""
    run(parser().parse_args())


if __name__ == "__main__":
    cli()
