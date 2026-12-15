---
name: skill_swat-research-interface
description: Add research objectives, scenario controls, run status or results to the existing SWATTools Streamlit interface.
---

# swat research interface

Start at `SWATTools/gui/app.py` and inspect existing workflow and config persistence. Reuse shared model and scoring services. Validate objectives and scenario inputs before running; display outlet, units, dates and baseline ID with results. Distinguish execution errors from valid missed targets. Preserve compatibility with older configs and expose missing backend capabilities accurately. Verify the normal entry point with a small or existing fixture where available. Do not launch agents from ordinary UI controls.
