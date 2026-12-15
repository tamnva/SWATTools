---
name: skill_git_workflow
description: Inspect and plan safe Git work in the SWATTools repository without losing unrelated changes.
---

# Git workflow

Start with `git status --short --branch`, the current branch and configured remotes. Inspect relevant diffs and recent history before deciding what belongs to the task. This repository normally uses `master` with `origin/master`; verify the live state instead of assuming it.

Preserve unrelated staged, unstaged and untracked files. Keep generated outputs, temporary run folders and secrets out of commits unless the user explicitly requests them. Use path-limited commands when the requested scope is narrow. Do not rewrite history or delete files as a cleanup shortcut.

For a handoff, report the branch, upstream, ahead/behind counts, changed paths, relevant checks and the next safe operation. A workflow inspection is read-only unless the user separately requests a commit, push, branch change or conflict resolution.
