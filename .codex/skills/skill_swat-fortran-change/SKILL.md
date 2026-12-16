---
name: skill_swat-fortran-change
description: Implement and verify an in-scope SWAT Fortran process change when inputs cannot represent the intervention.
---

# SWAT Fortran change

Use the accepted process specification, source revision and expected diagnostics. Make the smallest faithful change and preserve behavior when disabled. Verify a disabled regression against the original executable, conservation across affected stores and fluxes, boundary conditions and an enabled case with a predictable response. Record patch, build settings and any unavailable checks; compilation alone cannot verify the physics.

When adding or changing non-obvious Fortran logic, include a concise comment
explaining why the behavior is required, especially for process assumptions,
boundary handling, conservation safeguards or compatibility behavior. Do not
add comments that merely restate the code.
