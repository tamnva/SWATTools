---
name: skill_compile_swat
description: Build, execute and extract baseline and scenario runs through SWATTools in isolated directories.
---

# Compile and run SWAT

Inspect existing results first. Extraction alone needs no new build or run. Resolve config paths relative to the config file.

1. Reuse prepared TxtInOut or run `python -m SWATTools.model_setup --config CONFIG` (`setup_model_from_config`). Set `model_run.model_dir` to the setup manifest's `model` path yourself. Verify `file.cio` and weather coverage; GIS alone is not a finished setup. Preserve partial attempts and retry in a fresh directory.
2. Set `model_run.swat_executable` to the verified binary. Use [platform selection](../../../SWATTools/compile_model/executable.py) and `make_executable()` for manual Linux copies. Only rebuild if needed, using `compile_swat` with a separate output path. See [hosted deployment](../skill_streamlit_swat_deployment/SKILL.md) for cloud builds.
3. Set a new `model_run.output_dir` outside the source model. Configure `output_extraction` as in [user_outputs.json](../../../SWATTools/data/user_data/user_outputs.json). Run `python -m SWATTools.run_model --config CONFIG` (`run_model_from_config`). Keep verbose stdout in a study log outside the new run directory; check the exit code.
4. For a [short status check](scripts/run_status.py), run `python .codex/skills/skill_compile_swat/scripts/run_status.py RUN_DIR`. It checks completion, worker filenames, headers and first-row shape, **not** full coverage. Reject partial runs. Verify actual dates, locations, units and coverage before scoring. Hand off paths to the manifest, parameter sets, selections, extraction and logs; record hashes, revision and compiler options separately when needed.

## Extracting calibration targets

Read [target mapping](references/targets.md) for selections, nitrate units and simulation IDs, or [reservoir extraction](references/reservoir.md) for storage. Use [calibration checks](../skill_swat_calibration/SKILL.md#reusable-checks) for compact daily, score and progress summaries.

## Interrupted setup and unchanged replay

Replay the frozen winner, not the last worker. Keep the executable and output selection; use a new directory, `"parameters": []` instead of parameter selection and `"input_parameters": {"random_LHS": {"n_parameter_sets": 1, "seed": 1}}`. Compare all extracted dates and values to the saved run.

For [paired scenarios](../skill_scenario_diagnosis/SKILL.md), reuse the accepted `parameter_sets.csv` via `model_run.input_parameters.from_input_file.parameter_file` with matching selection columns. Hold forcing, dates, outputs and non-intervention inputs fixed. Check intervention-only outputs separately.
