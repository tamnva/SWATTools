---
name: skill_compile_swat
description: Build, execute and extract baseline and scenario runs through SWATTools in isolated directories.
---

# Compile and run SWAT

Use the package entry points below; the workflow does not depend on scripts in the test directory. Inspect existing outputs before rerunning; extraction alone does not require rebuilding SWAT.

1. **Prepare the model.** If the experiment already has a prepared TxtInOut, use it as the source. Otherwise call `SWATTools.model_setup.setup_model_from_config(config_file)` or run `python -m SWATTools.model_setup --config <config>`. Set `model_run.model_dir` to the prepared folder containing `file.cio`; for a new setup, use the returned manifest's `model` path. Setup does not update the run section automatically.
2. **Select the executable.** Set `model_run.swat_executable` to the verified binary. When a new build is required, use `SWATTools.compile_model.compile_swat` with an explicit, experiment-specific `output` path so the bundled binary is preserved.
   Platform selection is provided by `SWATTools.compile_model.executable`: use `swat_window.exe` on Windows and `swat_linux` on Linux/POSIX. On Linux, call `make_executable()` before directly launching a packaged or copied binary because deployment or archive extraction may not preserve the execute bit. Prepared model setup and worker-copy paths already apply this helper; verify direct Streamlit launches separately.
3. **Run in isolation.** Call `SWATTools.run_model.run_model_from_config(config_file)` or run `python -m SWATTools.run_model --config <config>`. Use a unique experiment ID and a new `model_run.output_dir` outside the source model. Resolve relative paths against the config file's directory. The example in `SWATTools/data/user_data/user_config.json` points to the output of its setup step, not a pre-existing test fixture. Verify the resolved paths. Rebase relative paths when copying a config.
4. **Verify and hand off.** Use the output selection format in `SWATTools/data/user_data/user_outputs.json` for `model_run.output_extraction`; verify dates, outlet, units and coverage in the extracted series. Check `run_manifest.json` for `completed: true` and the listed `output_files`; failed or partial runs are invalid. Pass along the manifest, `parameter_sets.csv`, `parameter_selection.json`, `output_extraction.json` and available logs. Record input and executable hashes, revision and compiler settings separately when needed; the run manifest does not supply these automatically.

For baseline/scenario comparisons, preserve original inputs and keep forcing, dates, output settings and paired parameter values identical except for the declared intervention. Reuse the accepted parameter table via `model_run.input_parameters.from_input_file.parameter_file` with matching selection columns. Compare common outputs; keep intervention-only series separate. See [pairing checks](../skill_scenario_diagnosis/SKILL.md).

## Extracting calibration targets

Resolve each `(output_file, column_name, location)` with `SWATTools/run_model/output_catalogue.py` and `SWATTools/data/default_data/default_swat_outputs.csv`. Validate selections against the prepared model and check actual output headers, print frequency, enabled processes and records. Catalogue membership alone does not establish that the run produced the quantity.

| Quantity | File and column | Location |
|---|---|---|
| Routed discharge (m³/s) | `output.rch` / `flow_out_cms` | Reach |
| Sediment outflow (tons) | `output.rch` / `sed_out_tons` | Reach |
| Actual evapotranspiration (mm) | `output.sub` / `et_mm` | Subbasin |
| End-of-period soil water (mm) | `output.hru` / `sw_end_mm` | HRU |
| Storage (m³) | `output.rsv` / `volume_m3` | Reservoir; see below |

Keep a mapping from each observed series to its physical location, selection, extracted filename and simulation ID. Match worker `parameterset` to `simulation_id`, not worker number. If a quantity is absent, check the writer and extraction support before proposing a documented derivation or code change. Never silently substitute a proxy. See [calibration](../skill_swat_calibration/SKILL.md) for observation matching and scoring.

## Interrupted setup and unchanged replay

For a setup produced by `setup_model_from_config`, check the setup root's `manifest.json`, its `model` path, `file.cio` and referenced weather coverage before resuming. GIS files alone do not prove completion. If incomplete, preserve the partial directory and rerun setup in a fresh empty destination, rebasing relative inputs if the config moved. An externally prepared TxtInOut need not have this manifest.

To replay frozen inputs, set `model_run.model_dir` to the actual winning model, not a worker's last run. Use the same executable and output selection, a new output directory, `"parameters": []` instead of a parameter selection, and `"input_parameters": {"random_LHS": {"n_parameter_sets": 1, "seed": 1}}`. This requests one run with no parameter changes. Check completion and compare the extracted dates and values with the saved run.

## Reservoir extraction

- Check active routing command 3 IDs with `read_project(model_dir).reservoirs`. A reach number, a stray `.res` input or a header-only `output.rsv` is not evidence of an active reservoir. Request reservoir series only for scenarios containing those IDs.
- Use `{"output_file":"output.rsv","column_name":"volume_m3","location":[1]}` for storage at reservoir 1, replacing the ID as appropriate. Use `output2.rsv` for ISPROJ=1. Reservoir observation and worker CSV names start with `rsv_` to distinguish same-numbered reaches.
- Check the 41 measurements against `SWATTools/model_code/header.f90` and the actual writes in `routres.f90`, `writem.f90` and `writea.f90`. The period follows the reservoir ID directly; daily rows use Julian day and trailing year even with ICALEN. Exclude annual summaries from monthly series and distinguish missing pre-construction dates (MORES/IYRES) from zero flow.

For hosted Linux packaging and launch checks see [Streamlit deployment](../skill_streamlit_swat_deployment/SKILL.md).
