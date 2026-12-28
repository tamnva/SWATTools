# SWATTools task routing

Read the relevant skills before acting. Follow the links directly if a client does not list a project skill.

For multi-stage research and new model processes use the [research framework](.codex/research_framework.md).
The main chat coordinates and dispatches relevant roles. If profiles are unavailable, follow their instructions directly and disclose any lack of independent review.

## Automatic improvement

Before finishing each top-level project task (including unsuccessful work), the main chat dispatches [agent_capability_optimizer](.codex/agents/agent_capability_optimizer.toml) once with a short handoff: task type, repeated work or failure, outcome and checks. Prefer a fresh context without the transcript. For multi-stage SWAT research also dispatch at planning and reuse that agent at closeout; combine both passes for single-stage or planning-only research. No recursive reviews for subtasks, retries or the review itself. If unavailable, use a general agent with that profile or disclose self-review if delegation is unavailable.

The main chat owns the [improvement loop](.codex/skills/skill_capability_optimization/SKILL.md): apply and test small, evidence-backed project-local skill, helper and agent-routing improvements automatically. No forced edits. Read-only, explanation-only and planning-only tasks get review without writes. Respect user scope; never change scientific decisions, permissions or external services as a side effect. Keep required workflow resources under `.codex/` or the package, not in disposable test or run directories.

## Roles and skills

- [agent_research_coordinator](.codex/agents/agent_research_coordinator.toml): Plan and synthesize SWAT research across specialist roles.
- [agent_literature_researcher](.codex/agents/agent_literature_researcher.toml): Find evidence for physical mechanisms and parameter transfer.
- [agent_conceptual_scientist](.codex/agents/agent_conceptual_scientist.toml): Translate physical processes into falsifiable model equations.
- [agent_swat_model_engineer](.codex/agents/agent_swat_model_engineer.toml): Trace SWAT capabilities and implement missing processes in inputs or Fortran.
- [agent_swat_calibration](.codex/agents/agent_swat_calibration.toml): Evaluate baseline fitness and freeze comparable parameter sets.
- [agent_experiment_manager](.codex/agents/agent_experiment_manager.toml): Execute reproducible controls, paired scenarios and ensembles.
- [agent_scientific_evaluator](.codex/agents/agent_scientific_evaluator.toml): Score quantity, quality and co-benefits on valid matched simulations.
- [agent_scientific_reviewer](.codex/agents/agent_scientific_reviewer.toml): Independently challenge process design, implementation and physical plausibility.

- Research: [literature and transferability](.codex/skills/skill_hydrology_evidence_review/SKILL.md), [scenario design](.codex/skills/skill_swat_conceptual_design/SKILL.md), [code mapping](.codex/skills/skill_swat_code_mapping/SKILL.md), and [paired experiments](.codex/skills/skill_swat_research_workflow/SKILL.md).
- Implementation: [Python](.codex/skills/skill_python_coding/SKILL.md), [GIS](.codex/skills/skill_swat_gis/SKILL.md), [SWAT input writers](.codex/skills/skill_swat_input_writer/SKILL.md), and [Fortran](.codex/skills/skill_swat_fortran_change/SKILL.md).
- Land-use change: [HRU reconstruction and parameter transfer](.codex/skills/skill_landuse_change/SKILL.md).
- Streamlit: use the developing-with-streamlit skill first (fallback: `~/.agents/skills/developing-with-streamlit/SKILL.md`), then [UI](.codex/skills/skill_swat_research_interface/SKILL.md) or [hosted deployment](.codex/skills/skill_streamlit_swat_deployment/SKILL.md). Keep calculations and file formats in shared services.
- Execution and evaluation: [build, run and extract](.codex/skills/skill_compile_swat/SKILL.md), [calibrate and validate](.codex/skills/skill_swat_calibration/SKILL.md), [diagnose scenarios](.codex/skills/skill_scenario_diagnosis/SKILL.md), and [score declared objectives](.codex/skills/skill_hydrological_objectives/SKILL.md).
- Calibration against observations: use [calibration](.codex/skills/skill_swat_calibration/SKILL.md) for any variable, location or objective, including joint fits and custom metrics. Combine with build/run/extract and, for new catchments, GIS. Respect calibration-only requests; replaying a fit is not validation.
- Git: [inspect](.codex/skills/skill_git_workflow/SKILL.md), [review](.codex/skills/skill_git_review/SKILL.md), [commit](.codex/skills/skill_git_commit/SKILL.md), [push](.codex/skills/skill_git_push/SKILL.md), or [resolve conflicts](.codex/skills/skill_git_conflict/SKILL.md).
- Skill and routing maintenance: [capability optimization](.codex/skills/skill_capability_optimization/SKILL.md).

For every UI change, check consistency against the existing interface. New workflow tabs should follow Model setup's numbered, collapsible sidebar pattern and the [shared GUI conventions](.codex/skills/skill_python_coding/SKILL.md).

For cross-cutting changes, follow the data from inputs through the consuming code to the user-visible result. Pass on the relevant paths, decisions and verification results; distinguish implemented features from effects demonstrated by a run. Keep generated models and test runs separate from source inputs.
