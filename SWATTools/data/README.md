# SWAT model setup data

Created by **Tam Nguyen and Codex**.

This package prepares SWAT hydrological model inputs using:

- DEM: [HydroSHEDS v1.1](https://www.hydrosheds.org/).
- Soil: [BUEK1000](https://download.bgr.de/bgr/Boden/BUEK1000DE/shp/buek1000de_v21.zip).
- Land use: [CORINE Land Cover 2018](https://land.copernicus.eu/en/products/corine-land-cover/clc2018).
- Weather: [DWD HYRAS](https://opendata.dwd.de/climate_environment/CDC/grids_germany/daily/hyras_de/precipitation/).
- [flow_cms_outlet.csv](./user_data/flow_cms_outlet.csv): Observed daily discharge (m³/s) at Silberhütte on the Selke (579605). Calibration: 2010–2025. Validation: 1 January–23 December 2026. Only dates overlapping the simulation after warm-up can be scored.

The supplied 2010–2015 series is unchanged. For 2016–2025 we used
[GLD daily means](https://gld.lhw-sachsen-anhalt.de/project/cardo3Apps/IDU_CMAPP_LFUBRB_Diagramme/Diagramm.aspx?diagramm_config=GW_WISKI&id_messstelle=1259384&id_parameter=10000003). The provisional 2026 values are arithmetic means of available
[15-minute observations](https://hvz.lsaurl.de/data/internet/stations/LHW/579605/Q/Durchfluss_Jahr.xlsx)
by local calendar day, accounting for daylight saving time. Across 53 days,
72 readings were missing (1–3 per day); none were interpolated. The partial
day of download (24 December 2026) is excluded.
Quelle: © Landesbetrieb für Hochwasserschutz und Wasserwirtschaft Sachsen-Anhalt (LHW), 2026 (Daten verändert).
[Nutzungsbedingungen](https://gld.lhw-sachsen-anhalt.de/content.aspx?method=CopyRight,UsageConstraints,ApplicationContent).

The packaged example uses the Selke outlet at 51.631126° N, 11.096832° E
with the original land cover, one subbasin (about 101.42 km²) and 42 HRUs.
The first simulation year is used for warm-up. Setup generates
default model parameters, not the fitted parameters of a calibration run.

The packaged inputs currently cover **Germany only**, so the default setup is restricted to Germany. A future European extension could use [E-OBS gridded weather data](https://www.ecad.eu/download/ensembles/download.php) alongside suitable Europe-wide terrain, soil, and land-use inputs. E-OBS integration is not implemented.

Model setup supports uncontrolled reservoirs at reach outlets, custom HRU
settings, multi-year crop rotations, dated conservation practices and water
use. See [Management and crop rotations](../../README.md#management-and-crop-rotations)
for the editor workflow and supported operations.

Edit [user_config.json](./user_data/user_config.json) to select inputs. Its `model_setup` section
controls GIS, weather and input generation, including optional `reservoirs`
and `management` assignments. `model_run` controls parameter sets, parallel
workers and output extraction. `find_behavioral_simulation` selects and
summarizes runs from a completed ensemble. The GUI saves the same sections
to a `config.json` in each output/run folder, preserving other sections.

## Observed data CSV

Use the filename shown under **Calibration → Select observed data → Show accepted file names**.
Dates use `YYYY-MM-DD`. Leave `value` blank for a missing measurement, not a zero.
Leave `calibration_or_validation` blank to exclude the row from both periods.
Keep both commas even when a field is blank.

```csv
date,value,calibration_or_validation
2026-06-26,0.118,calibration
2026-06-27,,calibration
2026-06-28,0.121,
2026-06-29,0.123,calibration
2026-06-30,0.125,calibration
2026-07-01,0.132,validation
2026-07-02,,validation
2026-07-03,0.128,
2026-07-04,,
2026-07-05,0.130,validation
```
