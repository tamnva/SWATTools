---
name: skill_hydrological-objectives
description: Score predeclared SWAT flood and low-flow objectives on paired discharge time series.
---

# hydrological objectives

Require outlet, units, timestep, dates, warm-up, missing-data policy, baseline and comparator before scoring. Align dates. For maximum daily discharge, calculate 100 × (baseline peak − scenario peak) / baseline peak; a nonpositive denominator is invalid. If comparing events, use predeclared common windows that allow timing shifts; daily maxima are not instantaneous peaks. For minimum seven-day mean use complete consecutive daily windows within the period, never bridge gaps, and distinguish this metric from days above a threshold. Report baseline, scenario, delta, threshold and achieved/not achieved/invalid, with the predeclared combined rule. Verify newly implemented scoring against a hand-computable case.
