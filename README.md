# SWATTools

SWATTools is a Python toolkit intended for working with SWAT code: setting up
SWAT models, calibrating them, and running scenario analyses. The current
version focuses on **SWAT 2012 hydrological model setup for Germany**. It can
delineate a watershed, create HRUs and SWAT input files, and run the model.
The interface supports manual SWAT runs and, when run locally, automatic
calibration with parameter ensembles.

## Management and crop rotations

In **Model setup → 5. Management → Water management**, add uncontrolled
reservoirs at reach outlets after delineation. After creating HRUs, use
**HRU management** to select target HRUs and edit their settings, repeating
crop rotations and dated conservation practices. Use **Water use and routing**
for withdrawals, transfers and point sources.

- **Crop rotations:** Build a multi-year sequence with 18 field operations,
  including planting, irrigation, fertilization, tillage and harvest. Schedule
  by calendar date or heat units. The editor adds the end-of-year marker
  automatically, including for fallow years.
- **Dated practices:** Schedule any of the 10 practices read by the bundled
  SWAT2012 build. Practice 9 (minimum residue) is not active in this build.

For an existing model, open **Scenario simulation → Management** to save
changes with a backup or create a separate copy. Use **Reservoirs** for
reservoir scenarios and **Management guide** for field definitions and
limitations. Run the prepared model from **Calibration**.

## Data used for the Germany setup

| Input | Source |
| --- | --- |
| DEM | [HydroSHEDS v1.1](https://www.hydrosheds.org/) |
| Soil map | [BÜK1000 V2.1](https://download.bgr.de/bgr/Boden/BUEK1000DE/shp/buek1000de_v21.zip) |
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

Run the bundled [example configuration](SWATTools/data/user_data/user_config.json) from the repository root in the order below.

These three functions use the same `user_config.json`, but each reads a different section:

| Function | Config section | What it does |
| --- | --- | --- |
| [`setup_model_from_config`](SWATTools/model_setup/main.py#L73) | `model_setup` | Prepares the SWAT model inputs. |
| [`run_swat_from_config`](SWATTools/run_model/config.py#L125) | `model_run` | Runs SWAT and returns the completed run manifest. |
| [`find_behavioral_simulations_from_config`](SWATTools/run_model/behavioral.py#L20) | `find_behavioral_simulation` | Analyzes a completed run and returns the flagged performance table and the 2.5th percentile, best-run, and 97.5th percentile time series. |

```powershell
swat-setup --config SWATTools/data/user_data/user_config.json
swat-run --config SWATTools/data/user_data/user_config.json
python -c "from SWATTools.run_model import find_behavioral_simulations_from_config; performance, series = find_behavioral_simulations_from_config('SWATTools/data/user_data/user_config.json')"
```

The example prepares `swat-output/example_setup/TxtInOut` and writes the ensemble
to `swat-output/example_run`. For another run, choose fresh directories and update
`model_setup.optional.output`, `model_run.model_dir`, `model_run.output_dir` and
`find_behavioral_simulation.manifest_file` together. Paths are relative to the config.

SWAT skips 2009 as warm-up. Both outlet and reach 1 flows are extracted daily
for 2010–2020 (`date,value,parameterset`). Only outlet flow (variable 1, m³/s)
is scored against [observations](SWATTools/data/user_data/flow_cms_outlet.csv)
(`date,value,calibration_or_validation`). The two example samples need not meet
the calibration NSE threshold; in that case the behavioral series is empty.

## SWAT2012 Fortran changes and known issues

The following notes cover SWATTools changes to the bundled Rev. 693 Fortran
source in [`SWATTools/model_code/`](SWATTools/model_code/). Source changes
require a rebuild to take effect in an executable.

### Implemented fixes and optimizations

- **Basin input parsing** ([`readbsn.f90`](SWATTools/model_code/readbsn.f90),
  `1cc9a9b`): Declare the comma position as an integer, matching the result
  of Fortran's `INDEX` intrinsic and its use as a loop index.
- **Dissolved-oxygen underflow** ([`subwq.f90`](SWATTools/model_code/subwq.f90)
  and [`watqual.f90`](SWATTools/model_code/watqual.f90), `da95eea`): Set
  oxygen after biochemical oxygen demand attenuation to zero when the
  exponential would fall below the normal double-precision range. Otherwise,
  retain the existing formula.
- **Daily Muskingum routing** ([`rtmusk.f90`](SWATTools/model_code/rtmusk.f90)):
  Compute bankfull wetted perimeter, bankfull discharge capacity, and routing
  coefficients once per reach-day instead of once per substep. This does not
  change timestep selection or the routing equations. On the 10-year test
  basin, reach, subbasin, and HRU outputs were byte-for-byte identical before
  and after the optimization in both routing modes.
- **Weather profiling; no cache added** ([`clicon.f90`](SWATTools/model_code/clicon.f90)):
  With ten synthetic elevation bands per subbasin in a 237-HRU, one-year
  benchmark, the elevation adjustment loop took about 5.4 ms (0.3% of total
  runtime). A 358-HRU case timed out, so the result does not rule out a
  bottleneck on other basins.

### Known issues not yet fixed

- **Daily Muskingum timestep selection** ([`rtmusk.f90`](SWATTools/model_code/rtmusk.f90)):
  The inherited routine does not enforce the lower timestep bound or recheck
  the upper bound after falling back to one-hour substeps. Five of seven
  reaches in the test basin exceeded the upper bound, giving the previous
  outflow a negative weight. Run completion does not validate peak flow or
  timing.
- **Routing-unit sediment transport** ([`readru.f90`](SWATTools/model_code/readru.f90)):
  The original reader commented out the input read for `tck` but still
  assigns it to the routing-unit sediment transport coefficient. The revised
  reader also leaves it undefined. Confirm the intended input layout and
  default before changing the reader.
- **Continuous fertilization** ([`confert.f90`](SWATTools/model_code/confert.f90)):
  The inherited `CSWAT=2` path uses an unassigned fertilizer index, `ifrt`,
  to look up organic nitrogen. The routine already loads the configured
  fertilizer ID into `it`.
- **Street sweeping** ([`sweep.f90`](SWATTools/model_code/sweep.f90) and
  [`sched_mgt.f90`](SWATTools/model_code/sched_mgt.f90)): The sweeping
  routine reads an unassigned curb fraction. The scheduler reads the
  configured value into a separate local variable but does not pass it on.
