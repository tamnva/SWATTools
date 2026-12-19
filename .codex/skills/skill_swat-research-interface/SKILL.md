---
name: skill_swat-research-interface
description: Add or refine research objectives, scenario controls, run status, results and GIS visualization maps in the existing SWATTools Streamlit interface.
---

# swat research interface

Start at `SWATTools/gui/app.py` and inspect existing workflow and config persistence. Reuse shared model and scoring services. Validate objectives and scenario inputs before running; display outlet, units, dates and baseline ID with results. Distinguish execution errors from valid missed targets. Preserve compatibility with older configs and expose missing backend capabilities accurately. Verify the normal entry point with a small or existing fixture where available. Do not launch agents from ordinary UI controls.

## Visualization maps

- Spatial snapshots and the narrower Temporal picker share `_map` in `SWATTools/gui/visualization_view.py`. Folium renders in an iframe: use `compact_map_controls` from `map_view.py` to load `styles.css` there. Scope hover cards to the `swat-viz-tooltip` class, not global tooltip rules or Model setup popups.
- Keep the OpenStreetMap and Satellite imagery switcher inside the map and independent of the result layer and date. A local GIS folder override supplies all three layers. Identify the selected variable in the compact results caption rather than a separate heading.
- Spatial result opacity defaults to 100%; apply the slider to result strokes and fills, including on hover, not to the background or legend. Put gauge markers at downstream endpoints, except at shared endpoints, where each marker goes 10 m upstream along its own reach (or at its start if shorter).
- Keep the feature ID and either the measurement with units, the time-series action, or a clear missing-output message. Check the card near the center and edges of a narrow map, including long labels. Verify hover on polygons, reaches and downstream nodes, and check that clicking still selects the correct time series.
