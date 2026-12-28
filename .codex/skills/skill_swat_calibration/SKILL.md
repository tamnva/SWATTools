---
name: skill_swat_calibration
description: Calibrate one or more SWAT variables at observed locations using built-in or custom objectives, track trials, replay selected fits and optionally validate or freeze paired baselines.
---

# SWAT calibration

## Reusable checks

From the repository root use `python -m SWATTools.run_model.calibration_checks` with a subcommand below instead of rewriting one-off scripts or printing entire logs. [Helper source](../../../SWATTools/run_model/calibration_checks.py). Examples use illustrative columns and thresholds; substitute the actual contract.

- `daily raw.csv daily.csv --timestamp time --value concentration --missing -9999`: unweighted mean of valid local samples, including partial days, with counts and blank gaps. Use only for mean quantities. Resolve ambiguous dates, time zones and duplicates first; specify `--encoding`, `--sep` and repeated `--missing` as needed. Writes a new file only.
- `score pairs.csv --start 2010-01-01 --end 2017-12-31 --target obs_Q sim_Q .8 --target obs_N sim_N .7`: one complete dated daily realization, separate observation masks, inclusive NSE minima. Exit 0 pass, 1 miss, 2 invalid. Verify units and location first. For separate ensemble files use the package performance table.
- `progress stage1.csv stage2.csv --target Q .8 --target N .7`: log columns `trial` and precomputed NSEs. If `status` exists, only ok, success or completed count. Reports invalid rows, joint passes and the row with the largest worst margin, not independent maxima. Use at milestones, not in a tight loop. This summary does not replace the declared selector or frozen replay.

When adapting the objective helper, pass aligned arrays rather than mixing a date-indexed Series and an unindexed simulation. Archive every feasible vector and its series by trial ID before reusing a worker; the last passing trial need not be the selected one.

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

1. Score unchanged inputs first. Diagnose residuals by process, season and location. Trace candidate parameters through [code mapping](../skill_swat_code_mapping/SKILL.md) and check that changes affect the intended output. Use physically defensible bounds and distinguish multipliers, relative increments and absolute values, including layers, clipping and dependent values.
2. Record seed, bounds and stopping rule. Build each proposal from immutable originals in isolated workers. Log trial ID, vector, status, paired counts, each raw score, constraint results and rank or best-so-far after each attempt. Never score stale output from a failed run.
3. Preserve selected inputs and dated series before worker reuse. Follow [unchanged replay](../skill_compile_swat/SKILL.md#interrupted-setup-and-unchanged-replay). Compare every target's dates and values, recompute all objectives and check unrounded thresholds. Investigate discrepancies before claiming success.
4. Report target-specific residuals, trade-offs and near-bound parameters. Replay checks reproducibility, not predictive skill. If validation is requested, evaluate frozen parameters on held-out dates without retuning. For paired interventions, freeze the accepted baseline or ensemble and pair by parameter set and forcing. Do not separately recalibrate interventions; treat structural recalibration as a separate model comparison.

## Discharge-specific checks

- For a new outlet, follow [GIS](../skill_swat_gis/SKILL.md). Compare requested and snapped coordinates in metres, check DEM edge contact, contributing area and unassigned cells. Trace active routing to each gauge; do not assume reach 1. Distinguish user-supplied station identity from independently verified coordinates.
- For daily `output.rch` without years, check each reach's entire Julian-day sequence including leap days. Cross-check year/day against `watout.dat` when it represents the same outlet. Prefer higher-precision FLOW_OUTcms for routed discharge. Do not shift dates to improve fit.
- Inspect flood magnitude and timing, recession, low flows and volume bias separately from aggregate fit. Positive HRU SURLAG overrides the basin fallback in `readhru.f90`. In this build `subbasin.f90` calls `gwmod_deep` and adds deep return flow, so RCHRG_DP is not a permanent loss fraction.
