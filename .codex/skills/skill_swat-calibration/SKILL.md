---
name: skill_swat-calibration
description: Calibrate and validate a SWAT baseline for paired intervention comparisons.
---

# swat calibration

Check station-to-reach mapping, units, completeness, warm-up, and separate calibration and validation periods. Inspect the existing utilities under `SWATTools/run_model`, including `objectives.py` for available fit metrics. Record bounds, seeds, fit and held-out flood/low-flow performance. Freeze the accepted baseline parameters or ensemble; pair scenarios by parameter set and forcing. Do not separately recalibrate each intervention to meet the target. Treat necessary structural recalibration as a separate model comparison.
