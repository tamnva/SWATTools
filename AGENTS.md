# SWATTools task routing

Use the relevant project skills directly for focused tasks. The specialist names below identify ownership, not a mandatory delegation chain. When a client does not list a skill, open its SKILL.md under .codex/skills.

- Research design and literature: agent_hydrological. For a paired experiment, coordinate with [the research workflow](.codex/skills/skill_swat-research-workflow/SKILL.md).
- Model setup, GIS, input writers, Python services and Fortran: agent_coding.
- Streamlit controls, maps and deployment: agent_gui. Keep calculations and file formats in the shared services.
- Model runs, baseline calibration and extraction: agent_model_execution.
- Independent comparison, scoring and diagnosis: agent_evaluation.
- Git operations: agent_git. Agent and skill maintenance: agent_optimize.

For every UI change, check consistency against the existing interface. New workflow tabs should follow Model setup's numbered, collapsible sidebar pattern and the [shared GUI conventions](.codex/skills/skill_python_coding/SKILL.md).

For cross-cutting changes, follow the data from inputs through the consuming code to the user-visible result. Pass on the relevant paths, decisions and verification results; distinguish implemented features from effects demonstrated by a run. Keep generated models and test runs separate from source inputs.
