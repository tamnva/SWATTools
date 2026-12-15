---
name: skill_swat-research-workflow
description: Coordinate a bounded SWAT research experiment with fixed objectives, specialist handoffs, paired runs and reproducible evidence.
---

# swat research workflow

The main Codex chat coordinates. Before running, fix the outlet, period, timestep, objective and threshold, intervention constraints, and simulation and revision limits. For planning-only requests, do not run simulations. For an authorized run with no stated budget, declare a small pilot cap before starting.

Route agent_hydrological → agent_coding (if mapping or implementation is needed) → agent_model_execution → agent_evaluation when the user requests delegation. Use agent_gui only for requested UI work. If a specialist is unavailable, state that and perform the same handoff directly.

Carry the experiment ID, objective version, hypothesis, baseline ID, scenario config, run manifests and evaluation result through the handoffs. Preserve originals; freeze baseline calibration and pair forcing and parameters. Check output validity before scoring. Iterate only when there is a specific evidence-based next hypothesis within budget. Stop on success, budget exhaustion or no defensible next step. Report achievements or failures with metrics, provenance, uncertainty and trade-offs; never redefine success after viewing results.

See [objective scoring](../skill_hydrological-objectives/SKILL.md) and [run provenance](../skill_compile_swat/SKILL.md).
