---
name: skill_scenario-diagnosis
description: Diagnose SWAT scenario validity, physical plausibility, trade-offs and uncertainty.
---

# scenario diagnosis

## Establish comparability

For config-driven runs, inspect both `run_manifest.json` files, completion flags, evaluation periods and listed output files. Resolve relative output paths from their manifest directories. Verify the intended intervention is present in the generated inputs. Check forcing, executable, warm-up, timestep, units and the physical outlet. After GIS edits the same numeric ID may denote a different location.

Match each worker CSV's `parameterset` to `simulation_id` in that run's `parameter_sets.csv`. Verify parameter values and definitions across runs; IDs alone are insufficient. Pair by physical location, variable, matched parameter set and date, never worker number or row order. Flag missing pairs, duplicate keys, gaps and nonfinite values. Do not substitute zeros for absent reservoir records or compare a new reservoir to a nonexistent baseline reservoir.

## Interpret the evidence

For invalid comparisons, identify the affected runs and the minimum correction needed. For valid comparisons, report baseline and scenario values, signed differences, units, period, location and uncertainty. Do not repair inputs, retune parameters or choose favorable events as part of scoring.

Separate invalid execution or incompatible data from a valid missed target. For partial evidence state what remains assessable. Apply [declared objectives](../skill_hydrological-objectives/SKILL.md) only to valid pairs. Report excluded counts and reasons. Check water balance, unexpected signs, peak timing and trade-offs among runoff, recharge, storage and evapotranspiration as applicable. Report sensitivity or ensemble spread when available; unknown uncertainty is not low uncertainty. Recommend a discriminating comparison if useful. Do not infer real-world effectiveness from simulation alone.
