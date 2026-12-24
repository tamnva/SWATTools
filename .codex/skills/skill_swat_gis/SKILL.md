---
name: skill_swat_gis
description: Implement or verify SWATTools DEM processing, D8 delineation, subbasin merging and splitting, reach geometry, GIS replay and HRU overlays.
---

# Watershed geometry and routing

Start with `SWATTools/model_setup/delineate.py` and `hru_overlay.py`. Distinguish the projected, metre-based DEM from WGS84 (longitude, latitude) saved points and the map's (latitude, longitude) order. Preserve the active area, threshold and watershed outlet when editing a partition.

- Merge a connected group with one exit or branches entering the same D8 cell. Sharing a downstream ID alone is insufficient. Group pre-junction outlets under one ID; keep the junction in the receiving basin. Sum contributing areas, but retain only the longest continuous in-basin river to the exit by physical distance, including diagonal and final connecting segments. Do not select by drainage area.
- Split on a snapped channel cell, not a polygon edge or an existing cut. After a merge, use the original channel network for picking and the current label raster for IDs.
- Rebuild labels, polygons, reach attributes and routing together in fresh output. Preserve the ordered single or grouped outlets under `delineation.subbasin_outlets`, watershed outlet first. Check both GUI persistence and headless setup replay.

Verify unchanged watershed mask and total area, a single outlet, no cycles, and a route to the outlet from every reach. Check revised IDs before HRU overlay, management assignment or SWAT input generation. Use `tests/test_basin_edits.py` for synthetic valley, routing and UI cases and `tests/test_dem_extent.py` for extent changes. For interface work see [map integration](../skill_swat_research_interface/SKILL.md).
