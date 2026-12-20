---
name: skill_capability_optimization
description: Decide when repeated SWATTools work should extend a skill, create a new skill, or update an agent capability map.
---

# Capability optimization

Use this workflow when a task appears repeatedly, an agent repeatedly rediscovers the same procedure, or several agents need a shared capability.

## Assess the pattern

1. Inventory the skills and their routes in `AGENTS.md`. If custom agent profiles exist, check whether they add responsibilities beyond the skills.
2. Compare the current request with available task history, recent handoffs, changed files and repeated verification steps when those artifacts are available.
3. Extract the recurring trigger, inputs, procedure, outputs, failure modes and verification criteria. Treat one-off examples as evidence, not proof of a recurring pattern.

## Choose the smallest useful change

- **No change:** the existing skill already covers the work and the repetition is incidental.
- **Extend a skill:** the same workflow is recurring but has a missing branch, tool, constraint, or project convention. Preserve the existing trigger and keep the new guidance narrowly scoped.
- **Create a skill:** the workflow has a distinct trigger, procedure, handoff or verification contract that would make an existing skill ambiguous or overloaded. Give it a discriminating description and a `SKILL.md` with only reusable guidance.
- **Update agents:** add the skill reference only to agents whose responsibilities genuinely require it. Do not attach every skill to every agent.

## Implement and validate

When the user asks for implementation, edit the smallest set of project-local files. Preserve `agent_` and `skill_` names, existing references and unrelated changes. Keep task-specific values in the task or experiment record rather than hard-coding them into a reusable skill.

Update [project routing](../../../AGENTS.md) when skill coverage changes. Use the skill-creator skill for new or substantially revised skills. From the repository root run `python .codex/skills/skill_capability_optimization/scripts/validate.py` (PyYAML). This checks YAML names and descriptions, local links, and routes, accepting the repository's `skill_` prefix. Custom agent profiles are optional and validated only if present. Separately check for overlapping instructions and verify technical claims against the implementation.

## Handoff

Report:

- repeated-task evidence and confidence;
- chosen action and why smaller alternatives were insufficient;
- skill files created or extended;
- agents that received the skill and why;
- validation performed and remaining uncertainty.

Preserve unrelated changes. When consolidating or retiring an agent or skill, migrate its useful guidance and update incoming references. Keep Git operations separate unless requested.
