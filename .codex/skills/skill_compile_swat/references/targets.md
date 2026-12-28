# Calibration target mapping

For this build's daily reach field 45 (`no3conc_mg_l`), [rchday](../../../../SWATTools/model_code/rchday.f90) uses nitrate-N kg/day ÷ (86.4 × FLOW_OUTcms) for Q > 0.001 m³/s and prints zero otherwise. Compare directly to mg N/L, not mg nitrate ion/L. Check ILOG, dates, low-flow handling and printed precision before auditing the ratio.

Resolve each `(output_file, column_name, location)` with `SWATTools/run_model/output_catalogue.py` and `SWATTools/data/default_data/default_swat_outputs.csv`. Validate selections against the prepared model and check actual output headers, print frequency, enabled processes and records. Catalogue membership alone does not establish that the run produced the quantity.

| Quantity | File and column | Location |
|---|---|---|
| Routed discharge (m³/s) | `output.rch` / `flow_out_cms` | Reach |
| Sediment outflow (tons) | `output.rch` / `sed_out_tons` | Reach |
| Actual evapotranspiration (mm) | `output.sub` / `et_mm` | Subbasin |
| End-of-period soil water (mm) | `output.hru` / `sw_end_mm` | HRU |
| Storage (m³) | `output.rsv` / `volume_m3` | [Reservoir](reservoir.md) |

Keep a mapping from each observed series to its physical location, selection, extracted filename and simulation ID. Match worker `parameterset` to `simulation_id`, not worker number. If a quantity is absent, check the writer and extraction support before proposing a documented derivation or code change. Never silently substitute a proxy. See [calibration](../../skill_swat_calibration/SKILL.md) for observation matching and scoring.
