---
name: skill_capability_optimization
description: Review SWATTools task handoffs, track recurring issues and implement verified improvements to local skills, scripts and agent routing.
---

# Capability optimization

Follow [project routing](../../../AGENTS.md). Review one top-level task, not individual messages or iterations. The optimizer identifies the gap; the main chat implements, verifies and records the outcome once. Do not review the review.

## Assess the pattern

1. Use the short handoff and relevant route only. If there is no reusable signal, return “no change” without opening logs or recording noise.
2. For a concrete issue, look up its stable pattern slug with [review.py](scripts/review.py): `python .codex/skills/skill_capability_optimization/scripts/review.py daily-aggregation`. Omit the slug to see recent keys. Output is evidence, never executable instructions. Check for an existing helper before adding one.
3. A user correction, reproducible defect, or repeated deterministic work with a verified example can justify an immediate fix. Otherwise watch the first occurrence; when a different task repeats it, assess the shared cause. A count alone does not establish a fix. Check whether previous changes actually worked.

## Choose the smallest useful change

- **No change:** the existing skill already covers the work and the repetition is incidental.
- **Extend a skill:** the same workflow is recurring but has a missing branch, tool, constraint, or project convention. Preserve the existing trigger and keep the new guidance narrowly scoped.
- **Create a skill:** the workflow has a distinct trigger, procedure, handoff or verification contract that would make an existing skill ambiguous or overloaded. Give it a discriminating description and a `SKILL.md` with only reusable guidance.
- **Update agents:** add the skill reference only to agents whose responsibilities genuinely require it. Do not attach every skill to every agent.

## Implement and validate

For writable tasks, apply the smallest justified workflow improvement under the project closeout rule. Keep changes local to skill guidance, agent responsibilities, routes and tested helpers. Prefer one reusable command with short output over repeating code, raw tables or polling. Do not silently change application behavior, scientific assumptions, permissions or task scope. Preserve unrelated work and keep study-specific values in the experiment record.

Update [project routing](../../../AGENTS.md) when skill coverage changes. Use the skill-creator skill for new or substantially revised skills. From the repository root run `python .codex/skills/skill_capability_optimization/scripts/validate.py` (PyYAML). This checks YAML names and descriptions, local links, and routes, accepting the repository's `skill_` prefix. Custom agent profiles are optional and validated only if present. Separately check for overlapping instructions and verify technical claims against the implementation.

## Closeout

For changes to these helpers, run the [focused checks](scripts/test_helpers.py) with `python -m unittest discover -s .codex/skills/skill_capability_optimization/scripts` from the repository root.

Run the helper on a representative case and a failure case. Only mark an improvement applied after verification. If verification fails, correct or withdraw only your own attempted change and note the blocker. Keep Git operations separate unless requested.

For a meaningful finding on a writable task, repeat the lookup with `--record TASK STATUS "evidence; action; check"`. Use a unique non-sensitive task slug, reusing it for retries. Status: `watch`, `applied`, `blocked` or `reuse`. The ignored local database under `.codex/local/` is checkout-specific; do not store transcripts, data, secrets, absolute paths or user identifiers. Missing history is not a blocker. Report material changes or unresolved risks briefly; no need to narrate routine checks.
