---
name: skill_streamlit_swat_deployment
description: Validate and prepare the native Linux SWAT executable for Streamlit Community Cloud deployment.
---

# Streamlit SWAT deployment

Use this skill when a Streamlit deployment must launch the bundled `swat_linux`
binary or when a deployed SWAT run fails with permission or shared-library
errors. It covers deployment packaging and runtime verification; it does not
replace hydrological calibration or scenario validation.

## Required deployment invariants

- The deployed binary must be a Linux ELF executable. Never use
  `swat_window.exe` on Streamlit Community Cloud.
- Keep `SWATTools/data/default_data/swat_linux` tracked with Git executable mode `100755`.
  Verify with `git ls-files --stage -- SWATTools/data/default_data/swat_linux`.
- Streamlit Community Cloud is Debian Linux. Put required apt packages in a
  repository-root `packages.txt`, one package per line. For the bundled SWAT
  build, include `libgfortran5` when the binary reports a missing
  `libgfortran.so.5`.
- Runtime code should still call
  `SWATTools.compile_model.executable.make_executable()` on packaged or copied
  binaries before direct execution, because extraction or copying can lose
  mode bits.

## Verification workflow

1. Inspect the binary before deployment with `file SWATTools/data/default_data/swat_linux` and
   `ldd SWATTools/data/default_data/swat_linux`; confirm the architecture is compatible and identify any
   `not found` libraries.
2. Confirm the Git mode is `100755`, `packages.txt` is at repository root, and
   the Linux binary is included in package data.
3. For an authorized deployment, verify the deployed revision after the rebuild. Community Cloud must rebuild dependencies for `packages.txt` to
   take effect.
4. Run one manual SWAT calibration case and confirm the worker copy exists,
   has execute permission, starts successfully, and produces the configured
   output files.
5. Distinguish failures: `Permission denied` indicates execute mode or a
   no-execute filesystem; `libgfortran.so.5 ... No such file` indicates the
   Debian runtime dependency is absent; an ELF or architecture error indicates
   the wrong binary was deployed.

## Handoff

Report the deployed commit, binary name and architecture, Git mode, apt
packages, Streamlit rebuild/reboot status, exact error if any, and the manual
run result. Do not claim the binary works from packaging checks alone; require
one successful Streamlit-side SWAT launch.
