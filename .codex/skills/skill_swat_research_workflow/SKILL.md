---
name: skill_swat_research_workflow
description: Plan and evaluate a bounded SWAT research experiment with fixed objectives, paired runs and reproducible evidence.
---

# swat research workflow

Use the [research framework](../../research_framework.md) for multi-stage studies and new processes. Apply the skills in [project routing](../../../AGENTS.md) directly, including the workflow self-review.

Before a comparison, identify the outlet, period, timestep, objective, intervention constraints and any agreed run limits. For a pass/fail decision, record the threshold and aggregation rule before viewing results. Otherwise report descriptive effects. For planning-only requests, do not run simulations. When scope is open-ended, start with a small diagnostic run and use the result to plan further work. Do not truncate a requested experiment to a pilot.

Design the scenario, map or implement it if needed, run the paired models, then evaluate the results. Change the UI only when requested.

Record the experiment ID, objective version, hypothesis, baseline ID, scenario config, run manifests and evaluation result in the experiment record. Preserve originals; freeze baseline calibration and pair forcing and parameters. Check output validity before scoring. Iterate only when there is a specific evidence-based next hypothesis within budget. Respect the agreed stopping rule and complete any requested validation and reporting. Report achievements or failures with metrics, provenance, uncertainty and trade-offs; never redefine success after viewing results.

See [objective scoring](../skill_hydrological_objectives/SKILL.md) and [run provenance](../skill_compile_swat/SKILL.md).
