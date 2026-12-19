---
name: skill_swat-conceptual-design
description: Translate a hydrological management hypothesis into a testable SWAT scenario, checking the repository implementation before proposing new model code.
---

# swat conceptual design

Identify affected HRUs, subbasins or reaches, their stores and fluxes, and intervention timing and extent.

Check the SWATTools implementation before deciding how to represent the intervention:

- Locate the relevant setup/input classes, GUI controls, writer or reader code, and consuming SWAT routines.
- Trace the proposed fields through their spatial key, units, bounds, timing, generated input files and model process.
- Prefer existing controls and input representations when they are physically defensible. For reservoirs, verify reach/outlet mapping, `.res` generation, reservoir numbering and routing behavior in the source code.
- If the existing implementation cannot represent the intervention, identify the missing process and describe it through equations, units, timestep, bounds and initial/boundary conditions. Recommend a source-code change only after this check.

State predicted effects and water-balance diagnostics; infiltration alone does not establish a low-flow benefit. Deliver a scenario specification, an implementation/source trace, and a comparison that could falsify the hypothesis.
