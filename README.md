# SWATTools

SWATTools is a Python toolkit intended for working with SWAT code: setting up
SWAT models, calibrating them, and running scenario analyses. The current
version focuses on **SWAT 2012 hydrological model setup for Germany**. It can
delineate a watershed, create HRUs and SWAT input files, and run the model.
File-based calibration functions and manual GUI runs are available. Automatic GUI
calibration and scenario analysis are not yet complete. Custom
land-use management options and reservoirs are not yet included.

## Data used for the Germany setup

| Input | Source |
| --- | --- |
| DEM | [HydroSHEDS v1.1](https://www.hydrosheds.org/) |
| Soil map | [SWAT EA soil data (`ea_soil`)](https://swat.tamu.edu/media/116408/ea_soil.zip) |
| Land use | [CORINE Land Cover 2018](https://land.copernicus.eu/en/products/corine-land-cover/clc2018) |
| Weather | [DWD HYRAS](https://opendata.dwd.de/climate_environment/CDC/grids_germany/daily/hyras_de/) |

The bundled example inputs and `QSWATRef2012.sqlite` are in
[`SWATTools/data/`](SWATTools/data/). See the [data notes](SWATTools/data/README.md)
for details. A future Europe-wide setup could use suitable Europe-wide terrain,
soil, and land-use data with [E-OBS weather data](https://www.ecad.eu/download/ensembles/download.php);
that extension is not implemented.

## Install/Run

Use Python 3.12 or newer. From this directory:

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -e .
```

For the reproducible Windows/Python 3.12 environment, install the pinned
dependencies instead:

```powershell
python -m pip install -r requirements-lock.txt
```

Launch the GUI with:

```powershell
streamlit run SWATTools/gui/app.py
```

To run the configuration workflow, edit [`SWATTools/data/config.json`](SWATTools/data/config.json), then run:

These three functions use the same `config.json`, but each reads a different section:

| Function | Config section | What it does |
| --- | --- | --- |
| [`setup_model_from_config`](SWATTools/model_setup/main.py#L73) | `model_setup` | Prepares the SWAT model inputs. |
| [`run_swat_from_config`](SWATTools/run_model/config.py#L125) | `model_run` | Runs SWAT and returns the completed run manifest. |
| [`find_behavioral_simulations_from_config`](SWATTools/run_model/behavioral.py#L20) | `find_behavioral_simulation` | Analyzes a completed run and returns the flagged performance table and the 2.5th percentile, best-run, and 97.5th percentile time series. |

```powershell
swat-setup --config SWATTools/data/config.json --output <prepared-model-folder>
swat-run --config SWATTools/data/config.json
python -c "from SWATTools.run_model import find_behavioral_simulations_from_config; performance, series = find_behavioral_simulations_from_config('SWATTools/data/config.json')"
```

The first command prepares the model; set `model_run.model_dir` to that output
folder before running the parameter sets. The third command finds behavioral
simulations from `find_behavioral_simulation`.
