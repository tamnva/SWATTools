---
name: skill_git_conflict
description: Diagnose and resolve Git merge or rebase conflicts while preserving both the user’s work and repository intent.
---

# Git conflict recovery

Identify whether the repository is in a merge, rebase, cherry-pick or other interrupted state before editing. List conflicted paths and inspect both sides plus nearby callers and tests. Resolve only conflicts within the requested scope, preserve compatible behavior from both sides, and avoid discarding changes merely to make the index clean.

After resolution, inspect the staged diff and run focused checks. Report unresolved paths, the continuation command (`git merge --continue`, `git rebase --continue`, or the appropriate operation), and any checks still required. Abort an operation only when the user explicitly requests it or when continuing would be unsafe and the user has chosen the abort.
