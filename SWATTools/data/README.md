# SWAT model setup data

Created by **Tam Nguyen and Codex**.

This package prepares SWAT hydrological model inputs using:

- DEM: [HydroSHEDS v1.1](https://www.hydrosheds.org/).
- Soil: [BUEK1000](https://download.bgr.de/bgr/Boden/BUEK1000DE/shp/buek1000de_v21.zip).
- Land use: [CORINE Land Cover 2018](https://land.copernicus.eu/en/products/corine-land-cover/clc2018).
- Weather: [DWD HYRAS](https://opendata.dwd.de/climate_environment/CDC/grids_germany/daily/hyras_de/precipitation/).
- flow_cms_outlet.csv: Streamflow at Steinerne Renne (https://hochwasservorhersage.sachsen-anhalt.de/)

The packaged inputs currently cover **Germany only**, so the default setup is restricted to Germany. A future European extension could use [E-OBS gridded weather data](https://www.ecad.eu/download/ensembles/download.php) alongside suitable Europe-wide terrain, soil, and land-use inputs. E-OBS integration is not implemented.

The app currently supports hydrological setup. Reservoir settings and crop management are not yet incorporated.

Edit [user_config.json](./user_config.json) to select inputs. Its `model_setup` section
controls GIS/weather and input generation; `model_run` controls parameter sets,
parallel workers and output extraction. `calibration` is reserved for the future
automatic workflow. Full-line `//` comments explain settings. Both commands use
this file and validate only their own section. The GUI saves the same sections
to a `config.json` in each output/run folder, preserving other sections.
