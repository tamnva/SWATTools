---
name: skill_swat-calibration
description: Calibrate one or more SWAT variables at observed locations using built-in or custom objectives, track trials, replay selected fits and optionally validate or freeze paired baselines.
---

# SWAT calibration

## Define each target before searching

- Record the observed quantity, source, spatial coverage, model output and location, units, timestep, aggregation, transformation, scoring dates, missing-data policy and objective. Separate optimization objectives from diagnostics and hard acceptance criteria. Preserve the requested metric, direction, threshold and strict or inclusive comparison. Do not assume outlet discharge, NSE or a numerical threshold.
- Follow [target extraction](../skill_compile_swat/SKILL.md#extracting-calibration-targets). Match physical meaning as well as units. For example, sum daily ET depths for a monthly total and area-weight across the observed footprint; compare storage snapshots at matching times, not as sums. Sediment load is not concentration; profile water depth is not a point sensor's volumetric moisture. Document any conversion and its required data.
- Inspect delimiters, dates, duplicates, missing codes and observation coverage. Check forcing and `file.cio` (IYR, NBYR, NYSKIP, IPRINT). Simulate warm-up but exclude it exactly once. Do not reserve validation dates for calibration-only requests.
- Align by location and date before passing paired arrays to `SWATTools/run_model/objectives.py`. Its helpers drop missing pairs. Fix a valid observation mask per target across trials; reject incomplete simulations, nonfinite scores and undefined metrics rather than rewarding missing data. Record paired counts. Score the requested period directly unless the objective specifies separate windows.

## Choose the scoring rule

Use `calculate_objective(observed, simulated, objective)` with an explicit key. Check `OBJECTIVE_FUNCTIONS` for current support.

| Key | Preferred direction | Interpretation |
|---|---|---|
| `nse`, `kge`, `r2` | Maximize | KGE uses standard deviation and mean ratios; R² is squared Pearson correlation, not agreement in magnitude. |
| `rmse`, `mae` | Minimize | Errors retain the scored variable's units. |
| `pbias` | Minimize absolute distance from zero | Report signed 100 × sum(sim − obs) / sum(obs); undefined for zero observed total. |

- For a custom metric, specify the formula, direction, units, transformations, zero handling and event windows as applicable. Implement a separate scorer if unsupported, test it on a hand-computable example and a degenerate case, and reuse it for replay. Do not substitute a built-in metric or claim native support.
- For joint calibration, evaluate every target on the same candidate parameter set. The behavioral selector in `SWATTools/run_model/behavioral.py` uses one metric, equal averaging and inclusive thresholds. Use it only when these match the request. An average passing does not prove each target passed.
- Apply required thresholds individually before ranking feasible candidates. For example, maximizing discharge KGE subject to an ET RMSE ceiling means filtering by ET first, then ranking by KGE. Do not average raw scores across different units or directions. Use declared scaling and weights or priorities; if preferences are unspecified, show nondominated trade-offs rather than inventing a unique winner. Report infeasibility if no candidate meets all requirements.

## Search and verify

1. Score unchanged inputs first. Diagnose residuals by process, season and location. Trace candidate parameters through [code mapping](../skill_swat-code-mapping/SKILL.md) and check that changes affect the intended output. Use physically defensible bounds and distinguish multipliers, relative increments and absolute values, including layers, clipping and dependent values.
2. Record seed, bounds and stopping rule. Build each proposal from immutable originals in isolated workers. Log trial ID, vector, status, paired counts, each raw score, constraint results and rank or best-so-far after each attempt. Never score stale output from a failed run.
3. Preserve selected inputs and dated series before worker reuse. Follow [unchanged replay](../skill_compile_swat/SKILL.md#interrupted-setup-and-unchanged-replay). Compare every target's dates and values, recompute all objectives and check unrounded thresholds. Investigate discrepancies before claiming success.
4. Report target-specific residuals, trade-offs and near-bound parameters. Replay checks reproducibility, not predictive skill. If validation is requested, evaluate frozen parameters on held-out dates without retuning. For paired interventions, freeze the accepted baseline or ensemble and pair by parameter set and forcing. Do not separately recalibrate interventions; treat structural recalibration as a separate model comparison.

## Discharge-specific checks

- For a new outlet, follow [GIS](../skill_swat-gis/SKILL.md). Compare requested and snapped coordinates in metres, check DEM edge contact, contributing area and unassigned cells. Trace active routing to each gauge; do not assume reach 1. Distinguish user-supplied station identity from independently verified coordinates.
- For daily `output.rch` without years, check each reach's entire Julian-day sequence including leap days. Cross-check year/day against `watout.dat` when it represents the same outlet. Prefer higher-precision FLOW_OUTcms for routed discharge. Do not shift dates to improve fit.
- Inspect flood magnitude and timing, recession, low flows and volume bias separately from aggregate fit. Positive HRU SURLAG overrides the basin fallback in `readhru.f90`. In this build `subbasin.f90` calls `gwmod_deep` and adds deep return flow, so RCHRG_DP is not a permanent loss fraction.
