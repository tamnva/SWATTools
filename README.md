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

## Install

Use Python 3.12 or newer. From this directory:

```powershell
python -m pip install -e .
```

The example raster and weather data are large. This repository configures `.tif`
and `.nc` files for Git LFS. Once the data are committed and pushed, a clone may
need `git lfs pull` to download them.

## Run

```powershell
python -m SWATTools --help
python -m SWATTools
```

The second command uses the [packaged configuration](SWATTools/data/config.json)
and writes results under `swat-output/`. Supply `--config path/to/config.json`
and `--output path/to/results` for your own inputs. The installed command
`swat-setup` runs the same workflow. For the local GUI, run:

```powershell
python -m streamlit run SWATTools/gui/app.py
```

If you generate SWAT inputs again in the same output folder—for example, after
changing the HYRAS year range—the existing model is retained. The new model and
its weather and configuration are saved under `model_generations/model_*/`.
Calibration follows the new TxtInOut by default; an explicitly selected custom
calibration folder is preserved.
On a hosted Streamlit server, the download at the end of **5. Write SWAT input**
exports the current model setup's GIS, weather, TxtInOut, configuration, and
manifest in one ZIP. The download at the end of **2. Calibration** exports the
session's selected tables, accepted observations, configuration snapshot, and
manual run folders in a separate ZIP.

In **Calibration → 5. Run SWAT**, adjust the parameter sliders and press
**Run SWAT**. This runs exactly one set in an isolated copy using the input paths
from step 1 and outputs selected in step 3. Choose an **Output variable** to plot
the completed simulation. Matching observed files uploaded in step 4 appear on
the same chart by date. If their dates fall outside the simulation period, both
series remain visible and the plot warns that they cannot be compared. Simulated
and observed lines use blue and orange. For each matching observed file, a table
below the plot reports NSE, KGE, R², RMSE, MAE, and percent bias separately for
calibration and validation rows. Scores with no valid paired dates are NaN.
Observed data
are optional; changing the dropdown does not rerun SWAT. Slider changes apply
only when Run SWAT is pressed again. Fixed parameters with equal bounds retain
that fixed value.

The [calibration module](SWATTools/run_model/) provides a file-based Python
workflow. A completed model run does not by itself establish that the model
is calibrated or scientifically validated.

## Run SWAT parameter sets from JSON

The packages are organized as `model_setup` (input preparation), `run_model`
(execution and calibration helpers), `model_code` (Fortran sources), and
`compile_model` (compiler helpers).

Both workflows can be called directly from Python:

```python
from SWATTools.model_setup import setup_model_from_config
from SWATTools.run_model import run_model_from_config

setup_manifest = setup_model_from_config("config.json")
# Set model_run.model_dir to setup_manifest["model"] before running.
run_manifest = run_model_from_config("config.json")
```

Each function returns its manifest. Setup also accepts `output=...` to override
the configured destination. Equivalent command-line entry points are:

```powershell
python -m SWATTools.model_setup --config config.json
python -m SWATTools.run_model --config config.json
```

The existing `swat-setup`, `swat-run`, and `run_swat_from_config` API remain available.

Both setup and execution use one configuration file with separate sections:

- `model_setup`: GIS, weather, outlet, HRUs and input generation settings.
- `model_run`: prepared model, executable, parameter sets and output extraction.
- `calibration`: reserved for automatic calibration, not executed yet.

The setup command reads only `model_setup`; `swat-run` reads only `model_run`.
Each validates only its own section. All paths remain relative to the file,
not to a section. Existing flat setup/run configs remain readable. The separate
packaged run configuration has been removed. The run model path is independent
of the setup destination: set `model_run.model_dir` to the prepared model you
want to execute. The GUI saves the same sectioned format; manual runs save their
one-set `model_run` section and preserve saved setup/calibration settings.

```powershell
python -m SWATTools.run_model.config --config SWATTools/data/config.json
# After installation: swat-run --config path/to/config.json
```

Or call the same function from Python (also available from `gui.app_support`):

```python
from SWATTools import run_swat_from_config

result = run_swat_from_config("SWATTools/data/config.json")
print(result["output_dir"])
```

The [shared configuration](SWATTools/data/config.json) runs two sampled
parameter sets on two workers using this checkout's `tests/TxtInOut` model and
the bundled compiled executable. An installed wheel does not contain that test
model: set `model_dir` to your own prepared TxtInOut folder. This runner does not
generate GIS or weather inputs; prepare the model first using the setup workflow.
All non-null paths resolve **relative to the JSON file**, including the executable.
When copying the example configuration elsewhere, update those paths.

| Setting | Meaning / default when omitted |
| --- | --- |
| `model_dir` | Required prepared model containing `file.cio` and its weather/input files |
| `swat_executable` | Path to executable; defaults to `swat.exe` inside the model |
| `output_dir` | Must not exist or be inside the model; null creates a unique folder under `./swat-output` |
| `n_parameter_sets` | Positive number of generated sets; default 1; ignored when a CSV is supplied |
| `n_workers` | Concurrent workers, capped at number of sets; 1 is sequential |
| `seed` | Reproducible Latin-hypercube sampling seed; default 42, null is random |
| `timeout_seconds` | Per-simulation timeout; default 3600 |
| `parameter_selection` | Selection CSV; null uses bundled ranges |
| `parameter_metadata` | Parameter layout CSV; null uses bundled metadata |
| `parameters` | Optional inline selection objects instead of CSV; `[]` repeats unchanged inputs |
| `parameter_sets` | Optional parameter-name-header CSV; each row replaces a generated set; null generates samples |
| `output_extraction` | Inline extraction objects (or a CSV path); null uses bundled output selection |
| `evaluation_start`, `evaluation_end` | ISO dates; null reads post-warmup period from `file.cio` |
| `save_snapshots` | Keep modified inputs and selected raw outputs for every set; default false |

Selection CSVs (and inline objects) use `Parameter,Change,Min,Max,Subbasin,Landuse,Soil,Slope`.
Change methods are `relative` (fractional change), `absolute` (add), and `replace`;
use `All` for unrestricted filters. The example JSON references the parameter-range
and output-extraction CSV files by path, with short `//` comments above each input.
The runner accepts full-line `//` comments in addition to standard JSON;
inline and block comments are not supported.

Sample CSV headers are the exact configured parameter names, in any order.
Supply one or multiple rows; the CSV row count overrides `n_parameter_sets` and
no samples are generated. Values must be numeric, finite and within the configured
bounds, interpreted using each parameter's `Change` method. An optional
`simulation_id` column supplies unique nonempty IDs; otherwise IDs start at 1.
Saved samples also use parameter-name headers, so they can be reused as input.
See [example supplied sets](SWATTools/data/parameter_sets_example.csv); to run
them with the bundled configuration, set `"parameter_sets": "parameter_sets_example.csv"`.

Extraction CSVs use `FileType,FileName,Column,Reach`, as illustrated by the
[bundled output selection](SWATTools/data/default_outputs.csv). Supported files
are `watout.dat`, `output.rch`, `output.sub`, and `output.hru`; unit IDs must exist
in your model, so adjust the bundled selection for smaller models.

Each worker gets a separate TxtInOut copy and runs its assigned sets sequentially.
The source model is unchanged. Results include sampled values, selections,
per-worker time-series CSVs keyed by `parameterset`, and a run manifest marking
success or failure. Worker CSVs together cover every simulation ID exactly once.
Raw outputs in worker folders hold only the last set; enable snapshots to retain
all sets. On failure, the function raises and keeps diagnostics; other workers
already running may finish their assigned sets before the error returns.

## R/Python parameter-update comparison agent

The legacy R/Python parameter-update comparison agent is not included in the
current project-local agent set. The current definitions use the `agent_`
prefix and are listed in `.codex/agents/`.

The current project-local agents focus on hydrological design, SWAT coding,
execution, evaluation, and the research interface.

The same [comparison harness](tests/compare_r_python_updates.py) can run directly:

```powershell
python tests/compare_r_python_updates.py
python tests/compare_r_python_updates.py --source C:/models/TxtInOut --selection C:/models/parameter_ranges.csv --parameter-set C:/models/parameter_set.csv
```
