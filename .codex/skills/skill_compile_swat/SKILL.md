---
name: skill_compile_swat
description: Build, execute and extract baseline and scenario runs through SWATTools in isolated directories.
---

# Compile and run SWAT

Use the package entry points below; the workflow does not depend on scripts in the test directory.

1. **Prepare the model.** If the experiment already has a prepared TxtInOut, use it as the source. Otherwise call `SWATTools.model_setup.setup_model_from_config(config_file)` or run `python -m SWATTools.model_setup --config <config>`. Set `model_run.model_dir` to the prepared folder containing `file.cio`; for a new setup, use the returned manifest's `model` path. Setup does not update the run section automatically.
2. **Select the executable.** Set `model_run.swat_executable` to the verified binary. When a new build is required, use `SWATTools.compile_model.compile_swat` with an explicit, experiment-specific `output` path so the bundled binary is preserved.
   Platform selection is provided by `SWATTools.compile_model.executable`: use `swat_window.exe` on Windows and `swat_linux` on Linux/POSIX. On Linux, call `make_executable()` before directly launching a packaged or copied binary because deployment or archive extraction may not preserve the execute bit. Prepared model setup and worker-copy paths already apply this helper; verify direct Streamlit launches separately.
3. **Run in isolation.** Call `SWATTools.run_model.run_model_from_config(config_file)` or run `python -m SWATTools.run_model --config <config>`. Use a unique experiment ID and a new `model_run.output_dir` outside the source model. Resolve relative paths against the config file's directory. The bundled config points to a repository test model: verify that fixture exists before using it for a smoke run, and use the study model for research.
4. **Verify and hand off.** Configure `model_run.output_extraction` for the required variable and outlet; verify dates, outlet, units and coverage in the extracted series. Check `run_manifest.json` for `completed: true` and the listed `output_files`; failed or partial runs are invalid. Record the resolved config, input and executable hashes, revision, compiler settings, seeds where relevant, exit status, logs and output paths.

For baseline/scenario comparisons, preserve original inputs and keep forcing, dates, output settings and paired parameter sets identical except for the declared intervention.

For Linux deployment checks, verify the binary with `file`, inspect permissions with `stat -c '%A %n'`, and run it from the model directory with `./swat_linux` or the model-local `./swat.exe` convention. A shell error for `swat_linux` without `./` can indicate PATH lookup rather than a missing or invalid binary.
