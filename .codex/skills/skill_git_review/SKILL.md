---
name: skill_git_review
description: Review SWATTools Git diffs for scope, correctness, generated files and commit readiness.
---

# Git review

Review staged and unstaged changes separately with `git diff` and `git diff --cached`. Check that every changed path belongs to the requested task, that deleted files were intentionally removed, and that generated outputs, credentials, temporary run directories and local environment files are excluded.

Read the relevant code or documentation around each change. Run the smallest meaningful verification available before recommending a commit. Report blocking issues first, then non-blocking observations, missing checks and a precise list of paths that are ready to stage. Do not stage or modify files during review unless explicitly asked.
