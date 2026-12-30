# SWATTools task routing

Read the relevant skills before acting. Follow the links directly if a client does not list a project skill.

For multi-stage research and new model processes use the [research framework](.codex/research_framework.md).
Apply the relevant skills directly in the current chat. Identify self-review as such and disclose when no independent scientific review was performed.

## Automatic improvement

Automatically apply [capability and token optimization](.codex/skills/skill_capability_optimization/SKILL.md) once at the end of every top-level SWATTools task, including failures, before the final reply. Check for avoidable token use and reusable fixes in the current chat. Also check the plan before multi-stage SWAT research. Do not trigger separate reviews for subtasks, retries or the review itself.

Apply and test small, evidence-backed improvements to local skills, helpers and routing. No forced edits. Read-only, explanation-only and planning-only tasks get review without writes. Respect user scope; never change scientific decisions, permissions or external services as a side effect. Keep required workflow resources under `.codex/` or the package, not in disposable test or run directories.

## Skills

- Research: [literature and transferability](.codex/skills/skill_hydrology_evidence_review/SKILL.md), [scenario design](.codex/skills/skill_swat_conceptual_design/SKILL.md), [code mapping](.codex/skills/skill_swat_code_mapping/SKILL.md), and [paired experiments](.codex/skills/skill_swat_research_workflow/SKILL.md).
- Implementation: [Python](.codex/skills/skill_python_coding/SKILL.md), [GIS](.codex/skills/skill_swat_gis/SKILL.md), [SWAT input writers](.codex/skills/skill_swat_input_writer/SKILL.md), and [Fortran](.codex/skills/skill_swat_fortran_change/SKILL.md).
- Land-use change: [HRU reconstruction and parameter transfer](.codex/skills/skill_landuse_change/SKILL.md).
- Streamlit: use the developing-with-streamlit skill first (fallback: `~/.agents/skills/developing-with-streamlit/SKILL.md`), then [UI](.codex/skills/skill_swat_research_interface/SKILL.md) or [hosted deployment](.codex/skills/skill_streamlit_swat_deployment/SKILL.md). Keep calculations and file formats in shared services.
- Execution and evaluation: [build, run and extract](.codex/skills/skill_compile_swat/SKILL.md), [calibrate and validate](.codex/skills/skill_swat_calibration/SKILL.md), [diagnose scenarios](.codex/skills/skill_scenario_diagnosis/SKILL.md), and [score declared objectives](.codex/skills/skill_hydrological_objectives/SKILL.md).
- Calibration against observations: use [calibration](.codex/skills/skill_swat_calibration/SKILL.md) for any variable, location or objective, including joint fits and custom metrics. Combine with build/run/extract and, for new catchments, GIS. Respect calibration-only requests; replaying a fit is not validation.
- Git: [inspect](.codex/skills/skill_git_workflow/SKILL.md), [review](.codex/skills/skill_git_review/SKILL.md), [commit](.codex/skills/skill_git_commit/SKILL.md), [push](.codex/skills/skill_git_push/SKILL.md), or [resolve conflicts](.codex/skills/skill_git_conflict/SKILL.md).

For every UI change, check consistency against the existing interface. New workflow tabs should follow Model setup's numbered, collapsible sidebar pattern and the [shared GUI conventions](.codex/skills/skill_python_coding/SKILL.md).

For cross-cutting changes, follow the data from inputs through the consuming code to the user-visible result. Pass on the relevant paths, decisions and verification results; distinguish implemented features from effects demonstrated by a run. Keep generated models and test runs separate from source inputs.
