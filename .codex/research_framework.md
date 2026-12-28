# SWATTools research framework

Start with a question, not a preferred outcome. Example request:

> Use the research agents to compare measures for summer water supply and nitrate export.
> Check whether SWAT represents each mechanism. If physics is missing, design,
> implement and test an isolated extension. Report what cannot be inferred.

Specify the catchment, data and run budget when available. For a design-only question,
stop at the design. This is a delegation protocol, not an unattended simulation service.

## Responsibility and execution order

The main chat owns the record and dispatches specialists, passing the record and
relevant evidence rather than relying on shared chat history. Use the coordinator
for planning and again for synthesis. Use only the stages relevant to the request.

- [agent_research_coordinator](agents/agent_research_coordinator.toml): Plan and synthesize SWAT research across specialist roles.
- [agent_literature_researcher](agents/agent_literature_researcher.toml): Find evidence for physical mechanisms and parameter transfer.
- [agent_conceptual_scientist](agents/agent_conceptual_scientist.toml): Translate physical processes into falsifiable model equations.
- [agent_swat_model_engineer](agents/agent_swat_model_engineer.toml): Trace SWAT capabilities and implement missing processes in inputs or Fortran.
- [agent_swat_calibration](agents/agent_swat_calibration.toml): Evaluate baseline fitness and freeze comparable parameter sets.
- [agent_experiment_manager](agents/agent_experiment_manager.toml): Execute reproducible controls, paired scenarios and ensembles.
- [agent_scientific_evaluator](agents/agent_scientific_evaluator.toml): Score quantity, quality and co-benefits on valid matched simulations.
- [agent_scientific_reviewer](agents/agent_scientific_reviewer.toml): Independently challenge process design, implementation and physical plausibility.

1. **Frame.** Coordinator defines the decision, baseline, comparison units and hypotheses.
   Define quantity by use (e.g. minimum seven-day flow at a supply point), quality by
   species and endpoint (e.g. seasonal outlet nitrate-N load), and any crop or cost
   constraints. Fix dates, aggregation, tolerance and missing-data rules before scoring.
   Without agreed targets describe changes rather than declaring success.
2. **Investigate in parallel.** Literature researcher gathers evidence; calibration
   specialist audits observations and existing baseline; engineer inventories current
   inputs and source. No fitting or scenario runs are implied by an audit.
3. **Design.** Conceptual scientist reconciles those findings in a process specification.
   Engineer traces the proposed representation from setup to outputs. Reviewer tests
   the specification independently before new physics is coded. Return discrepancies
   to the scientist and engineer; record the resolution, not just agreement.
4. **Implement and verify** using the decision tree below. Reviewer checks the
   implementation against the specification before production experiments.
   Calibration specialist assesses the actual baseline used for comparisons.
   If a change also alters baseline physics, evaluate that structural change separately
   and re-establish baseline suitability before attributing effects to management.
5. **Experiment.** Manager pairs controls and interventions on the same candidate
   build. Keep the original-build regression separate. Compare each measure alone
   and in combinations; for a two-factor additive contrast use AB - A - B + control
   on the same metric and matched realization. Disclose untested combinations.
6. **Evaluate.** Evaluator scores valid pairs, reports excluded pairs and checks
   intermediate responses. Reviewer independently checks raw budgets and challenges
   attribution. Coordinator reports trade-offs, uncertainty, gaps and next tests.
   If only one agent performed both passes, label this self-review.
7. **Iterate** only on a documented hypothesis within budget. Version changed
   assumptions or objectives and retain earlier results. Stop on the declared rule;
   a valid unfavorable result is not a software failure.

Follow the [project closeout rule](../AGENTS.md). Keep the optimizer finding separate from scientific review.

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

## Copyable experiment record and handoff

Keep one record per experiment in the isolated study directory, not in source inputs.
Append a handoff for each stage; use explicit unknowns rather than guessed values.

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
handoffs:
  - role: null
    inputs_and_versions: []
    decisions_and_artifact_paths: []
    checks_expected_actual_units: []
    status: null  # pass, revise, insufficient evidence, or not applicable
    uncertainties_and_blockers: []
    next_owner_and_action: null
results_and_claim_limits: []
```

## Acceptance exercises (synthetic, not study results)

| Exercise | Expected behavior |
| --- | --- |
| Existing SWAT control but missing writer | Engineer fixes the writer, demonstrates input uptake and avoids new Fortran physics. |
| Hypothetical well-mixed detention store, no losses, mix before release | Start 100 m³ and 1 kg N; add 50 m³ and 0.5 kg N; release 30 m³. Expect 120 m³ and 1.2 kg N remaining, 0.3 kg N exported. Reject a release above available volume or cap it per specification. |
| Empty store and no inflow | No withdrawal or export, no division by zero. Disabled extension reproduces original outputs within declared tolerance. |
| Dilution | 100 m³ at 10 mg N/L versus 200 m³ at 6 mg N/L: concentration falls but export rises from 1 to 1.2 kg N. Do not claim load reduction. |
| Flood peak improves but minimum seven-day flow falls | If no deterioration is allowed, reject the joint target even when the peak target passes. |
| Mismatched forcing or missing dates | Flag invalid comparisons; do not zero-fill or rank them. |
| Discharge observations only | Do not claim nitrate validation. Identify the missing observations. |
