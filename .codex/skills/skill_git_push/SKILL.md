---
name: skill_git_push
description: Safely push an explicitly authorized SWATTools commit to its configured Git remote.
---

# Git push

Push only after the user explicitly asks to push. Before pushing, verify the exact branch, upstream remote, commit to be pushed, ahead/behind state, clean or intentionally dirty worktree, and that the commit does not contain unrelated files or secrets. Fetch only when useful for resolving current remote state; do not overwrite local work.

Use the configured upstream when it is unambiguous. If the branch has no upstream, report the exact branch and remote that would be used and ask for the missing destination. After pushing, verify the resulting upstream state and report the remote, branch, commit hash and command result. Never force-push, delete a remote branch or bypass hooks unless explicitly requested.
