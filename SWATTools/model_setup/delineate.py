"""Delineate a DEM into a watershed, subbasins, and SWAT-style river reaches.

Execution order
---------------
The command-line entry point is ``main()``. It parses the DEM, WGS84 outlet,
stream-area threshold, snap radius, and output directory, then calls
``delineate()``. The GUI calls ``delineate()`` directly. Within ``delineate()``:

1. Validate inputs and read the single-band, projected DEM. Convert the
   stream-area threshold from km² to a number of DEM cells.
2. Call ``fill_and_route()`` to fill enclosed depressions in memory and find
   the D8 downstream cell for every valid DEM cell.
3. Call ``accumulate_and_upstream()`` to count contributing cells and build
   reverse-flow links for walking upstream.
4. Project the requested outlet to DEM coordinates, snap it to the nearest
   qualifying stream cell, and trace its upstream cells to form the basin.
5. Split stream cells into reaches at headwaters and junctions. Number the
   outlet reach 1, number upstream reaches, and assign each basin cell to the
   reach (subbasin) it drains into. ``SubbasinR`` is the next downstream
   reach's subbasin ID; 0 means the basin outlet.
6. Polygonize the subbasin raster. Calculate subbasin/reach attributes from
   DEM cells and flow paths; call ``slope_length()`` for each subbasin's
   empirical ``Sll`` value. Write ``subs1.shp`` and ``riv1.shp`` with their
   DBF/SHX/PRJ/CPG sidecars, then write ``subbasins.tif``.
7. Return a dictionary with subbasin/reach counts, snapped outlet row/column,
   and threshold cells.

Only ``delineate()`` (or ``main()`` through the CLI) should be called for a
complete run; the other functions are processing helpers. Outputs are GIS
products, not a runnable SWAT 2012 TextInOut. No QGIS GUI is required.
"""

from __future__ import annotations

import argparse
import heapq
import math
from collections import deque
from pathlib import Path

NEIGHBORS = ((-1, 0), (-1, 1), (0, 1), (1, 1),
             (1, 0), (1, -1), (0, -1), (-1, -1))

SUB_SCHEMA = {"geometry": "Polygon", "properties": {
    "Subbasin": "int32:9", "Area": "float:20", "Slo1": "float:24.15",
    "Len1": "float:24.15", "Sll": "float:24.15", "Csl": "float:24.15",
    "Wid1": "float:24.15", "Dep1": "float:24.15", "Lat": "float:24.15",
    "Long_": "float:24.15", "Elev": "float:24.15",
    "ElevMin": "float:24.15", "ElevMax": "float:24.15",
    "Bname": "str:80", "Shape_Len": "float:24.15",
    "Shape_Area": "float:20", "HydroID": "int32:9", "OutletID": "int32:9",
}}
RIV_SCHEMA = {"geometry": "LineString", "properties": {
    "Subbasin": "int32:9", "SubbasinR": "int32:9", "AreaC": "float:20",
    "Len2": "float:24.15", "Slo2": "float:24.15",
    "Wid2": "float:24.15", "Dep2": "float:24.15",
    "MinEl": "float:24.15", "MaxEl": "float:24.15",
    "Shape_Len": "float:24.15", "HydroID": "int32:9",
    "OutletID": "int32:9",
}}


def slope_length(mean_slope: float) -> int:
    """Map mean slope (rise/run fraction) to QSWAT's ``Sll`` in metres.

    Called while writing each subbasin feature. It has no file output.
    """
    if mean_slope < 0.01:
        return 120
    if mean_slope < 0.02:
        return 100
    if mean_slope < 0.03:
        return 90
    if mean_slope < 0.05:
        return 60
    return 30


def fill_and_route(elevation, valid, dx: float, dy: float):
    """Return one downstream flat cell index per DEM cell, or -1 at an exit.

    ``elevation`` and ``valid`` are same-shaped arrays; ``dx`` and ``dy`` are
    pixel dimensions in metres. Priority-flood conditioning is in memory only.
    Flats receive a tiny gradient toward their spill point. This is D8, not
    TauDEM's D-infinity method. Called before accumulation; writes no files.
    """
    import numpy as np

    height, width = elevation.shape
    raised = np.array(elevation, dtype="float64", copy=True)
    visited = np.zeros(valid.shape, dtype=bool)
    heap = []
    for r, c in np.argwhere(valid):
        if (r == 0 or c == 0 or r == height - 1 or c == width - 1 or
            any(not valid[r + dr, c + dc] for dr, dc in NEIGHBORS
                if 0 <= r + dr < height and 0 <= c + dc < width)):
            visited[r, c] = True
            heapq.heappush(heap, (raised[r, c], int(r), int(c)))
    while heap:
        level, r, c = heapq.heappop(heap)
        for dr, dc in NEIGHBORS:
            nr, nc = r + dr, c + dc
            if 0 <= nr < height and 0 <= nc < width and valid[nr, nc] and not visited[nr, nc]:
                visited[nr, nc] = True
                raised[nr, nc] = max(raised[nr, nc], np.nextafter(level, np.inf))
                heapq.heappush(heap, (raised[nr, nc], nr, nc))
    downstream = np.full(height * width, -1, dtype=np.int64)
    for r, c in np.argwhere(valid):
        best, chosen = 0.0, -1
        for dr, dc in NEIGHBORS:
            nr, nc = r + dr, c + dc
            if 0 <= nr < height and 0 <= nc < width and valid[nr, nc]:
                drop = raised[r, c] - raised[nr, nc]
                score = drop / math.hypot(dr * dy, dc * dx)
                if score > best:
                    best, chosen = score, nr * width + nc
        downstream[r * width + c] = chosen
    return downstream


def accumulate_and_upstream(downstream, valid):
    """Return ``(accumulation, head, sibling)`` for the D8 flow network.

    ``downstream`` comes from ``fill_and_route``; ``valid`` is the DEM mask.
    Accumulation includes the cell itself. ``head`` and ``sibling`` form a
    compact linked list of upstream neighbors for each cell. Called before
    outlet snapping and basin tracing; writes no files.
    """
    import numpy as np

    size = downstream.size
    indegree = np.zeros(size, dtype=np.int32)
    valid_flat = valid.ravel()
    for target in downstream[valid_flat]:
        if target >= 0:
            indegree[target] += 1
    accumulation = valid_flat.astype(np.int64)
    queue = deque(int(i) for i in np.flatnonzero(valid_flat & (indegree == 0)))
    head = np.full(size, -1, dtype=np.int64)
    sibling = np.full(size, -1, dtype=np.int64)
    for source in np.flatnonzero(valid_flat):
        target = downstream[source]
        if target >= 0:
            sibling[source], head[target] = head[target], source
    processed = 0
    while queue:
        source = queue.popleft()
        processed += 1
        target = downstream[source]
        if target >= 0:
            accumulation[target] += accumulation[source]
            indegree[target] -= 1
            if indegree[target] == 0:
                queue.append(int(target))
    if processed != int(valid.sum()):
        raise RuntimeError("D8 flow network contains a cycle")
    return accumulation, head, sibling


Point = tuple[float, float]
Outlet = Point | tuple[Point, ...]


def _cuts(outlet):
    """Sibling tributaries retain their separate last cells before the junction."""
    return outlet if isinstance(outlet[0], (list, tuple)) else (outlet,)


def merged_outlets(outlets, downstream: dict[int, int], selected: list[int], *,
                   receiving_cells=None) -> list:
    """Remove internal cuts and group tributaries meeting at the same D8 cell."""
    group = set(selected)
    if len(group) < 2 or not group.issubset(downstream):
        raise ValueError("Select at least two existing subbasins.")
    exits = sorted(i for i in group if downstream[i] not in group)
    if not exits or (len(exits) > 1 and (
        not receiving_cells or not downstream[exits[0]]
        or len({downstream[i] for i in exits}) != 1
        or len({receiving_cells[i - 1] for i in exits}) != 1
    )):
        raise ValueError("Select connected subbasins or tributaries meeting at the same confluence.")
    cuts = tuple(p for i in exits for p in _cuts(outlets[i - 1]))
    merged = cuts[0] if len(cuts) == 1 else cuts
    return [merged if i == exits[0] else point for i, point in enumerate(outlets, 1)
            if i not in group or i == exits[0]]


def split_point(folder: Path, lon: float, lat: float, outlets, *,
                network: Path | None = None) -> tuple[int, tuple[float, float]]:
    """Snap a map click to a displayed reach cell, never across an existing cut."""
    import fiona
    import rasterio
    from pyproj import Transformer

    with rasterio.open(folder / "subbasins.tif") as grid:
        project = Transformer.from_crs("EPSG:4326", grid.crs, always_xy=True)
        x, y = project.transform(lon, lat)
        tolerance = math.hypot(*grid.res)
        # After merging, use the original tributaries for snapping, but the
        # current label raster for IDs. A cut can be on any of those branches.
        bbox = (x - tolerance, y - tolerance, x + tolerance, y + tolerance)
        with fiona.open(network or folder / "riv1.shp") as rivers:
            points = (point for river in rivers.filter(bbox=bbox)
                      for point in river["geometry"]["coordinates"])
            point = min(points, key=lambda p: math.dist(p, (x, y)), default=None)
        if point is None or math.dist(point, (x, y)) > tolerance:
            raise ValueError("Click closer to a river inside the delineated watershed.")
        number = int(next(grid.sample([point]))[0])
        if not 1 <= number <= len(outlets):
            raise ValueError("Choose a river inside the delineated watershed.")
        if any(grid.index(*point) == grid.index(*project.transform(*cut))
               for cut in _cuts(outlets[number - 1])):
            raise ValueError("This point is already a subbasin outlet. Choose a point farther upstream.")
    return number, project.transform(*point, direction="INVERSE")


def _edited_links(ends, streams, head, sibling, downstream, width, dx, dy):
    """Find the longest channel to each exit, including the final junction segment."""
    import numpy as np

    link = np.zeros(streams.size, dtype=np.int32)
    def length(a, b):
        ar, ac = divmod(int(a), width)
        br, bc = divmod(int(b), width)
        return math.hypot((ar - br) * dy, (ac - bc) * dx)

    pending = deque()
    longest = [(-1.0, 0)] * len(ends)
    for number, cuts in enumerate(ends, 1):
        if len({downstream[c] for c in cuts}) != 1:
            raise ValueError("Grouped outlets must share a confluence cell.")
        for end in cuts:
            link[end] = number
            pending.append((end, length(end, downstream[end]) if number != 1 else 0.0))
    # Reverse D8 traversal stops at other outlets, including those on side branches.
    while pending:
        cell, distance = pending.popleft()
        index = link[cell] - 1
        best, start = longest[index]
        if distance > best or (distance == best and cell < start):
            longest[index] = (distance, int(cell))
        neighbor = head[cell]
        while neighbor >= 0:
            if streams[neighbor] and not link[neighbor]:
                link[neighbor] = link[cell]
                pending.append((neighbor, distance + length(cell, neighbor)))
            neighbor = sibling[neighbor]
    reaches = []
    for number, (_, start) in enumerate(longest, 1):
        path = [start]
        while (target := downstream[path[-1]]) >= 0 and link[target] == number:
            path.append(int(target))
        reaches.append(path)
    return link, reaches


def delineate(dem: Path, outlet_lon: float, outlet_lat: float, output: Path,
              subbasin_area_km2: float = 5.0, snap_radius_m: float = 2000.0, *,
              subbasin_outlets: tuple[Outlet, ...] = ()):
    """Run the complete DEM-to-subbasin/reach workflow described above.

    ``dem`` is a projected, metre-unit elevation raster; the outlet is WGS84
    longitude/latitude. ``output`` is created if needed. The stream-area
    threshold controls network density, not an exact subbasin area. Writes
    ``subs1.shp``, ``riv1.shp`` and sidecars, and ``subbasins.tif``.
    Optional WGS84 (longitude, latitude) cell centers replace the automatic
    junctions, in subbasin ID order with the watershed outlet first. A group
    of points denotes incoming tributaries sharing a single confluence.
    Returns ``subbasins`` and ``reaches`` counts,
    ``outlet_row_col`` (the snapped raster cell), and ``threshold_cells``.
    """
    import fiona
    import numpy as np
    import rasterio
    from pyproj import Transformer
    from rasterio.features import shapes
    from shapely.geometry import LineString, shape, mapping
    from shapely.ops import unary_union

    if subbasin_area_km2 <= 0 or snap_radius_m < 0:
        raise ValueError("Subbasin area must be positive; snap radius must be nonnegative")
    if not (-180 <= outlet_lon <= 180 and -90 <= outlet_lat <= 90):
        raise ValueError("Outlet longitude/latitude must be WGS84 coordinates")
    with rasterio.open(dem) as src:
        if src.count != 1 or src.crs is None or src.crs.is_geographic:
            raise ValueError("DEM must be one band in a projected CRS")
        if src.crs.linear_units.lower() not in ("metre", "metres", "meter", "meters", "m"):
            raise ValueError("DEM CRS units must be metres")
        if src.transform.b or src.transform.d:
            raise ValueError("Rotated DEM grids are unsupported")
        elevation = src.read(1, masked=True)
        valid = ~np.ma.getmaskarray(elevation)
        transform, crs, profile = src.transform, src.crs, src.profile.copy()
    if not np.any(valid):
        raise ValueError("DEM contains no valid cells")
    height, width = valid.shape
    dx, dy = abs(transform.a), abs(transform.e)
    threshold = max(1, math.ceil(subbasin_area_km2 * 1_000_000 / (dx * dy)))
    downstream = fill_and_route(elevation.astype("float64").filled(np.nan), valid, dx, dy)
    accumulation, head, sibling = accumulate_and_upstream(downstream, valid)

    x, y = Transformer.from_crs("EPSG:4326", crs, always_xy=True).transform(outlet_lon, outlet_lat)
    col_float, row_float = ~transform * (x, y)
    if not (0 <= row_float < height and 0 <= col_float < width):
        raise ValueError("Outlet is outside the DEM")
    radius_c, radius_r = math.ceil(snap_radius_m / dx), math.ceil(snap_radius_m / dy)
    r0, r1 = max(0, int(row_float) - radius_r), min(height, int(row_float) + radius_r + 1)
    c0, c1 = max(0, int(col_float) - radius_c), min(width, int(col_float) + radius_c + 1)
    candidates = []
    for r in range(r0, r1):
        for c in range(c0, c1):
            distance = math.hypot((r + 0.5 - row_float) * dy, (c + 0.5 - col_float) * dx)
            if valid[r, c] and accumulation[r * width + c] >= threshold and distance <= snap_radius_m + max(dx, dy):
                candidates.append((-distance, int(accumulation[r * width + c]), r * width + c))
    if not candidates:
        raise ValueError("No qualifying stream cell within snap radius; increase --snap-radius-m or decrease --subbasin-area-km2")
    outlet = max(candidates)[2]
    basin = np.zeros(height * width, dtype=bool)
    stack = [outlet]
    while stack:
        cell = stack.pop()
        if basin[cell]:
            continue
        basin[cell] = True
        neighbor = head[cell]
        while neighbor >= 0:
            stack.append(int(neighbor))
            neighbor = sibling[neighbor]
    streams = basin & (accumulation >= threshold)
    streams[outlet] = True
    stream_up = np.zeros(downstream.size, dtype=np.int16)
    for cell in np.flatnonzero(streams):
        target = downstream[cell]
        if target >= 0 and streams[target]:
            stream_up[target] += 1
    starts = [int(i) for i in np.flatnonzero(streams & (stream_up != 1))]
    link = np.zeros(downstream.size, dtype=np.int32)
    reaches = []
    for start in starts:
        number = len(reaches) + 1
        path = []
        cell = start
        while True:
            if link[cell]:
                raise RuntimeError("Overlapping stream links")
            link[cell] = number
            path.append(cell)
            target = downstream[cell]
            if target < 0 or not streams[target] or stream_up[target] != 1:
                break
            cell = int(target)
        reaches.append(path)
    if np.any(streams & (link == 0)):
        raise RuntimeError("Unassigned stream cells")
    # Number the outlet reach 1, then move upstream, as in the supplied
    # QSWAT example. The initial scan order is only an internal label.
    old_downlinks = {}
    old_upstreams = {number: [] for number in range(1, len(reaches) + 1)}
    for number, path in enumerate(reaches, 1):
        target = downstream[path[-1]]
        old_downlinks[number] = int(link[target]) if target >= 0 and streams[target] else 0
    for number, target in old_downlinks.items():
        if target:
            old_upstreams[target].append(number)
    ordered = []
    pending = deque([int(link[outlet])])
    while pending:
        old_number = pending.popleft()
        ordered.append(old_number)
        pending.extend(sorted(old_upstreams[old_number]))
    if len(ordered) != len(reaches):
        raise RuntimeError("Stream links do not connect to the outlet")
    renumber = np.zeros(len(reaches) + 1, dtype=np.int32)
    for new_number, old_number in enumerate(ordered, 1):
        renumber[old_number] = new_number
    link = renumber[link]
    reaches = [reaches[old_number - 1] for old_number in ordered]
    if subbasin_outlets:
        project = Transformer.from_crs("EPSG:4326", crs, always_xy=True)

        def locate(lon, lat):
            col, row = ~transform * project.transform(lon, lat)
            if not (0 <= row < height and 0 <= col < width):
                raise ValueError("A saved subbasin outlet lies outside the DEM.")
            cell = int(row) * width + int(col)
            if not streams[cell]:
                raise ValueError("A saved subbasin outlet is not on the current river network.")
            return cell

        ends = [tuple(locate(*p) for p in _cuts(entry)) for entry in subbasin_outlets]
        cells = [c for cuts in ends for c in cuts]
        if ends[0] != (outlet,) or len(set(cells)) != len(cells):
            raise ValueError("Subbasin outlets must be distinct and start with the watershed outlet.")
        link, reaches = _edited_links(ends, streams, head, sibling, downstream, width, dx, dy)
    else:
        ends = [(path[-1],) for path in reaches]
    # Assign hillslope cells by walking from stream links in reverse flow order.
    sub = link.copy()
    queue = deque(int(i) for i in np.flatnonzero(streams))
    while queue:
        cell = queue.popleft()
        neighbor = head[cell]
        while neighbor >= 0:
            if basin[neighbor] and sub[neighbor] == 0:
                sub[neighbor] = sub[cell]
                queue.append(int(neighbor))
            neighbor = sibling[neighbor]
    if np.any(basin & (sub == 0)):
        raise RuntimeError("Unassigned basin cells")
    sub_grid = sub.reshape((height, width))

    def center(cell):
        r, c = divmod(int(cell), width)
        return transform * (c + 0.5, r + 0.5)

    # Raster polygonization can return multiple pieces per subbasin.
    polygons = {}
    for geometry, value in shapes(sub_grid, mask=basin.reshape((height, width)), transform=transform):
        polygons.setdefault(int(value), []).append(shape(geometry))
    output.mkdir(parents=True, exist_ok=True)
    crs_wkt = crs.to_wkt()
    downstream_links = {}
    for number, path in enumerate(reaches, 1):
        target = downstream[path[-1]]
        downstream_links[number] = int(link[target]) if target >= 0 and streams[target] else 0

    # Distances to each link's downstream end approximate QSWAT's farthest
    # flow path (Len1). The actual routing is still this program's D8 network.
    distance_to_exit = np.full(downstream.size, np.nan, dtype=float)
    # Sibling branches stop on different cells. Measure all their hillslope
    # paths to the common junction, without taking its land from the next basin.
    for cuts in ends:
        if len(cuts) > 1:
            nr, nc = divmod(int(downstream[cuts[0]]), width)
            for cut in cuts:
                r, c = divmod(cut, width)
                distance_to_exit[cut] = math.hypot((nr - r) * dy, (nc - c) * dx)
    local_slope = np.zeros(downstream.size, dtype=float)
    for cell in np.flatnonzero(basin):
        target = downstream[cell]
        if target >= 0:
            r, c = divmod(int(cell), width)
            nr, nc = divmod(int(target), width)
            step_length = math.hypot((nr - r) * dy, (nc - c) * dx)
            local_slope[cell] = max(0.0, float(elevation[r, c]) - float(elevation[nr, nc])) / step_length
        if not np.isnan(distance_to_exit[cell]):
            continue
        chain = []
        current = int(cell)
        while np.isnan(distance_to_exit[current]):
            chain.append(current)
            next_cell = downstream[current]
            if next_cell < 0 or not basin[next_cell] or sub[next_cell] != sub[current]:
                break
            current = int(next_cell)
        for source in reversed(chain):
            next_cell = downstream[source]
            if next_cell >= 0 and basin[next_cell] and sub[next_cell] == sub[source]:
                r, c = divmod(source, width)
                nr, nc = divmod(int(next_cell), width)
                step_length = math.hypot((nr - r) * dy, (nc - c) * dx)
                distance_to_exit[source] = distance_to_exit[next_cell] + step_length
            else:
                distance_to_exit[source] = 0.0

    to_geographic = Transformer.from_crs(crs, "EPSG:4326", always_xy=True)
    cells_by_subbasin = {number: np.flatnonzero(sub == number) for number in polygons}
    with fiona.open(output / "subs1.shp", "w", driver="ESRI Shapefile",
                    schema=SUB_SCHEMA, crs_wkt=crs_wkt) as sink:
        for number, pieces in sorted(polygons.items()):
            geom = unary_union(pieces)
            cells = cells_by_subbasin[number]
            elevations = np.asarray(elevation).ravel()[cells]
            area_m2 = len(cells) * dx * dy
            area_km2 = area_m2 / 1e6
            end = reaches[number - 1][-1]
            if len(ends[number - 1]) > 1:
                end = int(downstream[end])
            end_r, end_c = divmod(end, width)
            outlet_elevation = float(elevation[end_r, end_c])
            farthest = int(cells[np.argmax(distance_to_exit[cells])])
            far_r, far_c = divmod(farthest, width)
            far_distance = float(distance_to_exit[farthest])
            mean_slope = float(np.mean(local_slope[cells]))
            centroid = geom.centroid
            longitude, latitude = to_geographic.transform(centroid.x, centroid.y)
            sink.write({"geometry": mapping(geom), "properties": {
                "Subbasin": number, "Area": area_m2 / 1e4,
                "Slo1": mean_slope * 100, "Len1": far_distance,
                "Sll": slope_length(mean_slope),
                "Csl": max(0.0, (float(elevation[far_r, far_c]) - outlet_elevation) / far_distance * 100)
                       if far_distance else 0.0,
                "Wid1": 1.29 * area_km2 ** 0.6, "Dep1": 0.13 * area_km2 ** 0.4,
                "Lat": latitude, "Long_": longitude,
                "Elev": float(np.mean(elevations)), "ElevMin": outlet_elevation,
                "ElevMax": float(np.max(elevations)), "Bname": "",
                "Shape_Len": 0.0, "Shape_Area": geom.area,
                "HydroID": 300000 + number, "OutletID": 100000 + number}})
    with fiona.open(output / "riv1.shp", "w", driver="ESRI Shapefile",
                    schema=RIV_SCHEMA, crs_wkt=crs_wkt) as sink:
        for number, path in enumerate(reaches, 1):
            end = path[-1]
            target = downstream[end]
            points = [center(cell) for cell in path]
            if target >= 0 and basin[target]:
                points.append(center(target))
            if len(points) == 1:
                points.append(points[0])
            line = LineString(points)
            start_r, start_c = divmod(path[0], width)
            end_r, end_c = divmod(end, width)
            last_elevation = float(elevation[end_r, end_c])
            if target >= 0 and basin[target]:
                target_r, target_c = divmod(int(target), width)
                last_elevation = float(elevation[target_r, target_c])
            first_elevation = float(elevation[start_r, start_c])
            drain_area_km2 = sum(int(accumulation[c]) for c in ends[number - 1]) * dx * dy / 1e6
            sink.write({"geometry": mapping(line), "properties": {
                "Subbasin": number, "SubbasinR": downstream_links[number],
                "AreaC": drain_area_km2 * 100, "Len2": line.length,
                "Slo2": max(0.0, first_elevation - last_elevation) / line.length * 100
                        if line.length else 0.0,
                "Wid2": 1.29 * drain_area_km2 ** 0.6,
                "Dep2": 0.13 * drain_area_km2 ** 0.4,
                "MinEl": min(first_elevation, last_elevation),
                "MaxEl": max(first_elevation, last_elevation),
                "Shape_Len": line.length,
                "HydroID": 200000 + number, "OutletID": 100000 + number}})
    profile.update(driver="GTiff", dtype="int32", nodata=0, compress="deflate")
    with rasterio.open(output / "subbasins.tif", "w", **profile) as sink:
        sink.write(sub_grid, 1)
    padded = np.pad(valid, 1, constant_values=False)
    basin_grid = basin.reshape(height, width)
    touches_edge = any(np.any(basin_grid & ~padded[1+dr:1+dr+height, 1+dc:1+dc+width])
                       for dr, dc in NEIGHBORS)
    return {"subbasins": len(polygons), "reaches": len(reaches), "touches_dem_edge": touches_edge,
            "receiving_cells": [int(downstream[path[-1]]) for path in reaches],
            "subbasin_outlets": list(subbasin_outlets) if subbasin_outlets else
                                [to_geographic.transform(*center(path[-1])) for path in reaches],
            "outlet_row_col": divmod(outlet, width), "threshold_cells": threshold}


def main() -> None:
    """Parse CLI options, call ``delineate()``, and print its summary dict."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dem", required=True, type=Path)
    parser.add_argument("--outlet-lon", required=True, type=float)
    parser.add_argument("--outlet-lat", required=True, type=float)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--subbasin-area-km2", type=float, default=1.0)
    parser.add_argument("--snap-radius-m", type=float, default=2000.0)
    args = parser.parse_args()
    print(delineate(args.dem, args.outlet_lon, args.outlet_lat, args.output,
                    args.subbasin_area_km2, args.snap_radius_m))


if __name__ == "__main__":
    main()
