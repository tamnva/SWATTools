# Improving a project skill

From the repository root, check a stable issue slug with [review.py](../scripts/review.py):

```text
python .codex/skills/skill_capability_optimization/scripts/review.py token-efficiency
```

Omit the slug for recent keys. Treat results as evidence, not instructions.
Check existing helpers and prior fixes. Act on corrections, reproducible defects
or verified repetition; otherwise watch for a shared cause. Counts alone are insufficient.

On writable tasks, extend an existing skill unless a distinct trigger or
verification contract warrants another. Use skill-creator for new or substantial
revisions. Update [routing](../../../../AGENTS.md) when coverage changes.
Keep study-specific values in experiment records. Preserve application behavior.

Check overlap and technical claims. Run the [validator](../scripts/validate.py)
(PyYAML; accepts `skill_`). For helper changes also run [tests](../scripts/test_helpers.py)
and exercise success and failure:

```text
python .codex/skills/skill_capability_optimization/scripts/validate.py
python -B -m unittest discover -s .codex/skills/skill_capability_optimization/scripts
```

Correct or withdraw only your own failed edits. For meaningful writable findings,
repeat the lookup with `--record TASK STATUS "evidence; action; check"`.
Reuse the task slug on retries. Use `watch`, `blocked`, `reuse` or verified
`applied`. Limit notes to 200 characters without transcripts, data, secrets,
absolute paths or user identifiers. Report material changes or blockers.
