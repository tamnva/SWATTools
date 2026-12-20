---
name: skill_python_coding
description: Modify and develop SWATTools Python code while preserving project conventions and consistent Streamlit UI behavior.
---

# Python coding for SWATTools

Use this skill when changing existing Python code, adding Python functionality, or extending the Streamlit interface. Inspect the nearest related modules and their callers before editing; preserve public APIs, configuration keys, file formats, and existing behavior unless the request changes them.

## Project conventions

- The package targets Python 3.12 or newer as declared in `pyproject.toml`.
- Use `from __future__ import annotations` in new modules, standard-library imports first, third-party imports second, and local `SWATTools` imports last.
- Prefer `pathlib.Path`, explicit type annotations, small focused functions, and docstrings for public functions. Follow the surrounding formatting and naming instead of introducing a new style or broad refactor.
- When adding or changing non-obvious logic, include a concise comment explaining why the behavior is required; do not add comments that merely restate the code.
- Reuse existing configuration and service boundaries: `SWATTools.config`, `model_setup`, `run_model`, `compile_model`, and the helpers already present in `SWATTools.gui`.
- Keep setup, execution, extraction, calibration and evaluation logic out of Streamlit widgets when a reusable package function can own it. Avoid duplicating calculations in the UI.

## Python implementation workflow

1. Read the relevant module, its tests or examples if present, and all direct callers.
2. State the smallest change that satisfies the request and identify compatibility-sensitive inputs and outputs.
3. Implement with existing dataclasses, configuration sections, exceptions and helper functions where they fit.
4. Handle invalid paths, missing data, malformed configuration and partial work explicitly at the boundary that owns the failure.
5. Verify the normal entry point with focused tests or a small deterministic smoke check. For import or syntax checks, use the configured project interpreter. Do not run a full SWAT simulation unless requested or required by the change.
6. Report files changed, verification performed, and any unavailable checks.

## Documentation scope

Do not modify `README.md` during ordinary code or configuration changes unless
the user explicitly requests a README or documentation update.

## Manual and line-by-line test scripts

When preparing a test file for direct or line-by-line execution, anchor paths
to an explicit folder path for the test file (for example, a `TEST_FOLDER`
constant supplied by the user). Do not derive the repository root with
`Path(__file__).resolve().parents[1]` for this workflow. Keep the test-folder
path visible and easy to edit so the script can be run independently from the
repository working directory. Keep the executable statements at module level
for this workflow; do not wrap them in a `def main()` entry point.

## Consistent graphical interface

For Streamlit changes, start at `SWATTools/gui/app.py` and inspect the relevant view/helper module before adding code. Reuse the existing workflow stages, `st.session_state` keys, keyed widgets, callbacks and helpers from `app_support.py`, `workflow.py`, `map_view.py`, `calibration_view.py` and `config_persistence.py`.

- Add interface elements in the existing stage or view rather than creating a parallel navigation pattern.
- Use the established `styles.css` palette, spacing, headers, expanders, buttons, notices and status conventions. Add a CSS class there when styling is genuinely reusable; do not scatter large inline styles.
- Format all header navigation tabs, including About this app, like Model setup: shared typography, spacing, hover style, and primary-button active color. Highlight exactly one visible view; use callbacks so selection and styling update together.
- For every new or revised workflow tab, compare its sidebar with Model setup. Group controls in sequentially numbered native collapsible boxes using `workflow_sidebar_step`; keep the header help in the same order and derive it from the same step labels. Keep informational pages such as About separate from workflow steps.
- Treat consistent element design as a requirement for every UI change: reuse established controls, layout, spacing, and state styles for the same purpose. In the browser, compare the affected tab with Model setup and check that help opens below its label, steps expand and collapse, and switching tabs preserves expected inputs.
- On a fresh launch show About this app by default (preserve explicit workflow deep links). Hide the left workflow sidebar and its reopen control while About is visible; restore normal sidebar behavior on workflow navigation. Preserve the previous stage and input values across About visits.
- Give widgets stable, unique keys and make reruns preserve state. Disable actions when prerequisites are missing or a background job is running.
- Keep labels, help text and status messages concise and action-oriented. Show paths, units, dates and errors where they affect a user decision.
- Preserve compatibility with saved configurations and hosted/local Streamlit behavior. Expose unavailable backend capabilities instead of presenting a nonfunctional control.

Do not silently change hydrological objective definitions, model inputs, or run provenance while making a UI change.

