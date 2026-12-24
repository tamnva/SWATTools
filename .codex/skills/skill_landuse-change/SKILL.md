---
name: skill_landuse-change
description: Prepare and verify static SWAT land-use change scenarios from replacement maps or conversion rules, rebuilding HRUs and transferring calibrated parameters by subbasin priority.
---

# Static land-use change

Start with the frozen calibrated TxtInOut and its corresponding GIS setup. Reclassify a copy or align a replacement categorical map by nearest neighbour. Verify the lookup, reconciling changed IDs without merging distinct classes that share a SWAT code. Keep the watershed, subbasins, routing, DEM, soil map and slope classes fixed. Repeat the [GIS overlay](../skill_swat-gis/SKILL.md) and [write fresh inputs](../skill_swat-input-writer/SKILL.md). Verify the mask, area by subbasin and class transitions.

For each target HRU, search only the frozen model. Match **land-use class + soil + slope class** together, never by HRU number or land use alone. Apply the first available tier:

1. **Same subbasin:** inherit the previous calibrated parameters and schedule for the exact combination, even if its area or ID changed.
2. **Other subbasins:** if absent locally, inherit from an exact combination elsewhere. If multiple donors qualify, use a reproducible tie-break (lowest subbasin ID, then HRU ID unless a study-specific rule is given). Record alternatives and flag differing parameter sets.
3. **No exact match:** retain the newly generated defaults, including soil parameters. Do not borrow from a different land use just because soil and slope match.

Keep regenerated geometry, area fractions, IDs, counts and file links. Drop obsolete HRUs and remap location-specific schedule references to the target. Preserve the target's basin, subbasin, channel and water-body settings, weather, run controls and executable. Do not apply calibration twice.

Log each target key, transfer tier, donor subbasin and HRU (if any), and area. Summarize counts and area by tier. Verify local matches outrank remote matches and partial matches fall back to defaults. Rebuild the unchanged map as a control and compare its outlet discharge with the frozen model. For [paired experiments](../skill_swat-research-workflow/SKILL.md), compare completed runs at the same outlet and dates after identical warm-up. Report units, period, changes and sensitivity to imported or default parameters.
