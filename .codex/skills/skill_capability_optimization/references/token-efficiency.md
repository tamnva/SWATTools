# Token efficiency

Compare the same task before and after. Count only instructions and references
actually loaded, plus repeated reads and tool output. Prefer reported usage;
never claim billing savings from text size.

For selected skills or Markdown paths run [context_size.py](../scripts/context_size.py)
from the repository root:

```text
python .codex/skills/skill_capability_optimization/scripts/context_size.py skill_git_commit skill_capability_optimization
```

Without arguments it ranks five large entry points, not per-task usage.
The estimate assumes English prose; compare characters for code or other languages.

- Keep triggers and shared constraints upfront. Link occasional procedures by
  condition. Merge only if common tasks get cheaper.
- Reuse unchanged results. Filter paths and columns; expand relevant details
  from summaries. For Git, still inspect scoped diffs before staging.
- Prefer tested helpers and completion signals over repeated commands and logs.
  Preserve failures, uncertainty and required checks.

For edits follow [verification](improvements.md). Compare routine and uncommon
cases, including new references. Report the measured difference and trade-offs.
Never rerun costly studies just to measure context.
