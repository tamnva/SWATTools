---
name: skill_swat_input_writer
description: Write or revise SWAT2012 model setup and scenario input files, including reservoir .res values, units, comments and fixed-width records.
---

# SWAT input writer

When transferring external rotations (e.g. HYPE), document the land-use crosswalk and starting phase. Convert elemental N to product mass using the actual mineral and organic fractions, distribute each dose over its specified period, and avoid double-counting automatic fertilizer or internally recycled residues. Check both parsed annual N totals and executed operations per HRU/year; rate agreement alone does not prove execution.

Trace the setup and scenario callers to the shared writer. Check the matching Fortran READ statements, formats and conversions in `SWATTools/model_code` before changing records. Use the units stored on disk, not internal model units.

For single-value parameter records, follow the pond input style: right-align ordinary values in 16 columns, pad through column 20, then write `| ABBREV: Brief description [unit]`. The pipe is in column 21 (one-based). If the value exceeds 20 characters, preserve it and insert four spaces before the pipe. Use uppercase abbreviations and indicate dimensionless values with `[-]` or a meaningful label such as `[code]`.

For reservoirs, use `Reservoir.input_lines` in `SWATTools/model_setup/reservoir.py` and check `readres.f90`. Preserve the title, monthly headings, six-value rows and both A13 filename slots. Keep storage in 10^4 m3 and release in m3/s. Verify the saved file's record order, comment positions, overflow spacing and numeric values with `tests/test_reservoir_scenario.py`.

For crop rotations and dated practices, trace `SWATTools/model_setup/management_catalog.py` and `management.py` against `readmgt.f90`, `sched_mgt.f90` and `readops.f90`. Preserve fixed slots, calendar versus heat-unit timing and automatic year boundaries (17). Check active cases rather than assuming every numbered operation is implemented. Verify round trips, selective edits across different HRUs and unchanged non-target records with `tests/test_management.py`. Distinguish a written setting from a simulated effect.

For water management, verify the active routing file and referenced inputs. Check reach, subbasin and reservoir IDs separately, including transfers and withdrawals after renumbering. For output verification see [reservoir extraction](../skill_compile_swat/SKILL.md).
