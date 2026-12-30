# SWATTools research framework

Start with a question, not a preferred outcome. Example request:

> Compare measures for summer water supply and nitrate export.
> Check whether SWAT represents each mechanism. If physics is missing, design,
> implement and test an isolated extension. Report what cannot be inferred.

Specify the catchment, data and run budget when available. For a design-only question,
stop at the design. Keep one experiment record and apply only the skills needed
for the requested stages.

## Execution order

1. **Frame.** Use the [research workflow](skills/skill_swat_research_workflow/SKILL.md)
   to define the decision, baseline, comparison units and hypotheses.
   Define quantity by use (e.g. minimum seven-day flow at a supply point), quality by
   species and endpoint (e.g. seasonal outlet nitrate-N load), and any crop or cost
   constraints. Fix dates, aggregation, tolerance and missing-data rules before scoring.
   Without agreed targets describe changes rather than declaring success.
2. **Investigate.** Review [evidence and transfer limits](skills/skill_hydrology_evidence_review/SKILL.md),
   [audit the baseline and observations](skills/skill_swat_calibration/SKILL.md) for each
   endpoint and [trace the current inputs and code](skills/skill_swat_code_mapping/SKILL.md).
   An audit does not imply fitting or running scenarios.
3. **Design.** Write a [process specification](skills/skill_swat_conceptual_design/SKILL.md)
   and trace the proposed representation from setup to outputs. Before coding,
   derive expected balances and limiting cases. Check competing mechanisms,
   identifiability, spatial scale and overlap with existing routines. Record how
   discrepancies were resolved.
4. **Implement and verify** using the decision tree below. Apply the relevant
   [input writer](skills/skill_swat_input_writer/SKILL.md) or
   [Fortran](skills/skill_swat_fortran_change/SKILL.md) skill. Check the actual code
   against the specification and reconstruct a test from raw diagnostics before
   production runs. Assess the baseline used for comparisons.
   If a change also alters baseline physics, evaluate that structural change separately
   and re-establish baseline suitability before attributing effects to management.
5. **Experiment.** Use the [run skill](skills/skill_compile_swat/SKILL.md) to pair
   controls and interventions on the same candidate build. Match forcing, parameters,
   replicates, warm-up and periods. Record manifests, seeds, hashes and failures.
   Stop on invalid controls. Keep the original-build regression separate. Compare each measure alone
   and in combinations; for a two-factor additive contrast use AB - A - B + control
   on the same metric and matched realization. Disclose untested combinations.
6. **Evaluate.** [Check comparability](skills/skill_scenario_diagnosis/SKILL.md),
   report exclusions and [score valid pairs](skills/skill_hydrological_objectives/SKILL.md).
   Check raw budgets and intermediate responses for compensating errors and
   alternative explanations. Distinguish concentration from load, dilution from
   removal, and water availability from total flow. Report trade-offs, uncertainty,
   gaps and next tests. Label these checks as self-review unless an independent
   review took place.
7. **Iterate** only on a documented hypothesis within budget. Version changed
   assumptions or objectives and retain earlier results. Stop on the declared rule;
   a valid unfavorable result is not a software failure.

Follow the [project closeout rule](../AGENTS.md). Keep workflow improvements separate from scientific review.

## Representation decision

- Existing management input faithfully represents mechanism: use it and verify uptake.
- SWAT already supports it but SWATTools does not: extend setup/writer and test round-trip.
- Parameter proxy: justify range, scale and causal interpretation; label omitted pathways.
- Missing process with defensible equations: implement an opt-in Fortran extension.
  Trace inputs, initialization, timestep order, transfers, transformations and diagnostics.
  Preserve originals and isolate builds and runs. Test disabled against original,
  enabled against analytical cases, boundary values, repeated timesteps and unaffected units.
- Missing evidence or incompatible scale: document alternatives, data needed and what
  can still be tested. Never silently substitute a different intervention.

For each control volume check initial storage + inputs + production - outputs -
consumption - final storage. Use consistent units and predeclared absolute/relative
tolerances. Internal transfers cancel at the larger scale. Track transformed nitrogen
in its destination pool or explicit loss pathway. Check for negative stores, excess
withdrawal, duplicate routing, timing shifts and timestep sensitivity. Failed checks
go back to engineering or design before ranking. Conservation is necessary, not proof
of realism. Compare to independent observations where available; otherwise label
predictions unvalidated for that endpoint.

## Copyable experiment record

Keep one record per experiment in the isolated study directory, not in source inputs.
Record the result of each stage; use explicit unknowns rather than guessed values.

```yaml
experiment_id: null
question: null
hypotheses_and_falsifiers: []
domain: {locations: [], dates: null, timestep: null, warmup: null}
objectives: {version: null, metrics_units_targets: [], joint_rule: null, missing_data: null}
constraints: {budget: null, stop_rule: null}
baseline: {id: null, source_revision: null, build: null, forcing: null, parameters: null}
observations_and_fit_limits: []
evidence_and_process_spec: []
scenario_configs_and_source_traces: []
checks_and_tolerances: []
paired_manifests_and_exclusions: []
stages:
  - stage: null
    inputs_and_versions: []
    decisions_and_artifact_paths: []
    checks_expected_actual_units: []
    status: null  # pass, revise, insufficient evidence, or not applicable
    uncertainties_and_blockers: []
    next_action: null
results_and_claim_limits: []
```

## Acceptance exercises (synthetic, not study results)

| Exercise | Expected behavior |
| --- | --- |
| Existing SWAT control but missing writer | Fix the writer, demonstrate input uptake and avoid new Fortran physics. |
| Hypothetical well-mixed detention store, no losses, mix before release | Start 100 m³ and 1 kg N; add 50 m³ and 0.5 kg N; release 30 m³. Expect 120 m³ and 1.2 kg N remaining, 0.3 kg N exported. Reject a release above available volume or cap it per specification. |
| Empty store and no inflow | No withdrawal or export, no division by zero. Disabled extension reproduces original outputs within declared tolerance. |
| Dilution | 100 m³ at 10 mg N/L versus 200 m³ at 6 mg N/L: concentration falls but export rises from 1 to 1.2 kg N. Do not claim load reduction. |
| Flood peak improves but minimum seven-day flow falls | If no deterioration is allowed, reject the joint target even when the peak target passes. |
| Mismatched forcing or missing dates | Flag invalid comparisons; do not zero-fill or rank them. |
| Discharge observations only | Do not claim nitrate validation. Identify the missing observations. |
