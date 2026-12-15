---
name: skill_git_commit
description: Prepare and create a scoped, verified Git commit for SWATTools when the user explicitly requests it.
---

# Git commit

Commit only after the user explicitly requests a commit or has clearly authorized committing as part of the task. Recheck status and review the exact diff immediately before staging. Stage explicit paths, never `git add .` or `git add -A` in a dirty worktree with unrelated changes.

Run the relevant focused checks before committing. Use a short imperative message that describes the user-visible change. After committing, verify the commit with `git status --short --branch` and `git show --stat --oneline HEAD`; report the hash, message, paths and checks. Do not amend or rewrite an existing commit unless explicitly requested.
