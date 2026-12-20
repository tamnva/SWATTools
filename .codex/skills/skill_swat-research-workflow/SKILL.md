---
name: skill_swat-research-workflow
description: Coordinate a bounded SWAT research experiment with fixed objectives, specialist handoffs, paired runs and reproducible evidence.
---

# swat research workflow

The main Codex chat coordinates. Before a comparison, identify the outlet, period, timestep, objective, intervention constraints and any agreed run limits. For a pass/fail decision, record the threshold and aggregation rule before viewing results. Otherwise report descriptive effects. For planning-only requests, do not run simulations. When scope is open-ended, start with a small diagnostic run and use the result to plan further work. Do not truncate a requested experiment to a pilot.

Route agent_hydrological → agent_coding (if mapping or implementation is needed) → agent_model_execution → agent_evaluation when the user requests delegation. Use agent_gui only for requested UI work. If a specialist is unavailable, state that and perform the same handoff directly.

Carry the experiment ID, objective version, hypothesis, baseline ID, scenario config, run manifests and evaluation result through the handoffs. Preserve originals; freeze baseline calibration and pair forcing and parameters. Check output validity before scoring. Iterate only when there is a specific evidence-based next hypothesis within budget. Respect the agreed stopping rule and complete any requested validation and reporting. Report achievements or failures with metrics, provenance, uncertainty and trade-offs; never redefine success after viewing results.

See [objective scoring](../skill_hydrological-objectives/SKILL.md) and [run provenance](../skill_compile_swat/SKILL.md).
