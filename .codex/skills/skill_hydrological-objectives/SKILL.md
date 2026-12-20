---
name: skill_hydrological-objectives
description: Score predeclared SWAT flood and low-flow objectives on paired discharge time series.
---

# hydrological objectives

Require outlet, units, timestep, dates, warm-up, missing-data policy, baseline and comparator before scoring. Align dates. For maximum daily discharge, calculate 100 × (baseline peak − scenario peak) / baseline peak; a nonpositive denominator is invalid. If comparing events, use predeclared common windows that allow timing shifts; daily maxima are not instantaneous peaks. For minimum seven-day mean use complete consecutive daily windows within the period, never bridge gaps, and distinguish this metric from days above a threshold. Report baseline, scenario, delta, threshold and achieved/not achieved/invalid, with the predeclared combined rule. Verify newly implemented scoring against a hand-computable case.

For ensembles compute one effect per verified pair before applying the agreed aggregation rule. Do not use a difference of ensemble envelopes as a paired effect. For example, a peak falling from 100 to 80 m³/s has a signed change of −20 m³/s and a reduction of 20%. Report whether the criterion is inclusive. If no threshold or combined rule was supplied, report the metrics without inventing a verdict.
