# SWATTools task routing

Read the relevant skills before acting. Follow the links directly if a client does not list a project skill. No named specialist profiles are required.

- Research: [literature and transferability](.codex/skills/skill_hydrology-evidence-review/SKILL.md), [scenario design](.codex/skills/skill_swat-conceptual-design/SKILL.md), [code mapping](.codex/skills/skill_swat-code-mapping/SKILL.md), and [paired experiments](.codex/skills/skill_swat-research-workflow/SKILL.md).
- Implementation: [Python](.codex/skills/skill_python_coding/SKILL.md), [GIS](.codex/skills/skill_swat-gis/SKILL.md), [SWAT input writers](.codex/skills/skill_swat-input-writer/SKILL.md), and [Fortran](.codex/skills/skill_swat-fortran-change/SKILL.md).
- Land-use change: [HRU reconstruction and parameter transfer](.codex/skills/skill_landuse-change/SKILL.md).
- Streamlit: use the developing-with-streamlit skill first (fallback: `~/.agents/skills/developing-with-streamlit/SKILL.md`), then [UI](.codex/skills/skill_swat-research-interface/SKILL.md) or [hosted deployment](.codex/skills/skill_streamlit_swat_deployment/SKILL.md). Keep calculations and file formats in shared services.
- Execution and evaluation: [build, run and extract](.codex/skills/skill_compile_swat/SKILL.md), [calibrate and validate](.codex/skills/skill_swat-calibration/SKILL.md), [diagnose scenarios](.codex/skills/skill_scenario-diagnosis/SKILL.md), and [score declared objectives](.codex/skills/skill_hydrological-objectives/SKILL.md).
- Calibration against observations: use [calibration](.codex/skills/skill_swat-calibration/SKILL.md) for any variable, location or objective, including joint fits and custom metrics. Combine with build/run/extract and, for new catchments, GIS. Respect calibration-only requests; replaying a fit is not validation.
- Git: [inspect](.codex/skills/skill_git_workflow/SKILL.md), [review](.codex/skills/skill_git_review/SKILL.md), [commit](.codex/skills/skill_git_commit/SKILL.md), [push](.codex/skills/skill_git_push/SKILL.md), or [resolve conflicts](.codex/skills/skill_git_conflict/SKILL.md).
- Skill and routing maintenance: [capability optimization](.codex/skills/skill_capability_optimization/SKILL.md).

For every UI change, check consistency against the existing interface. New workflow tabs should follow Model setup's numbered, collapsible sidebar pattern and the [shared GUI conventions](.codex/skills/skill_python_coding/SKILL.md).

For cross-cutting changes, follow the data from inputs through the consuming code to the user-visible result. Pass on the relevant paths, decisions and verification results; distinguish implemented features from effects demonstrated by a run. Keep generated models and test runs separate from source inputs.
