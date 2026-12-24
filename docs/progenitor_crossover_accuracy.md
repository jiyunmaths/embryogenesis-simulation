# Bounded crossover timestep qualification

This registration addresses only the transient accuracy gate left open by the
[common-state crossover](progenitor_transport_crossover_assessment.md). It does
not revise that study's failed status or add a biological condition.

The [machine-readable protocol](progenitor_crossover_accuracy_protocol.json)
pins the prior registration, result, audit, initial fields and saved trajectories,
and all 144 completed BDF/Radau reference files. Reuse all 24 preparations and
the exact initial-file bytes. Continue the same three fixed transport contexts
for the same 100 model-time units without noise, cue, motion or division.

The new Euler steps are 0.000625 and 0.00125. The new coarse arm must reproduce
the old fine arm bitwise for every sampled cell and ligand field, one-unit G/N
average, readout window and inherited secretion/loss counter. The existing
limits are unchanged: maximum normalized reference-path error 0.002, paired
step discrepancy 0.003, reference-window error 0.002, with the same budget,
projection, physicality and transport-conservation gates. Both steps must pass;
no favorable-only subset is accepted.

Full reference files remain in the original output and are read using pinned
hashes. No adaptive integration is rerun and no bulky reference copies are made.
Every reference must be present, successful, correctly shaped, finite, and match
the exact inherited initial state. Missing or malformed input is a failed gate
or stops execution before a new study directory is created.

Readouts, strict band thresholds, paired-effect rules and the all-24 denominator
are unchanged. Check individual-cell classifications, opposing-pattern flags,
retention flags and context-effect decisions across timesteps and references.
A separate reader uses independently written equations and readouts without
producer imports, checking saved increments, windows, budgets, hash pins,
reference coverage and bitwise replay. Unsaved all-step extrema remain producer
records; this check does not independently reconstruct every Euler step.

Stop after this one declared pair. Any failure remains visible; no automatic
further refinement or scientific expansion follows. Zero new developmental
histories are generated. Distinct chemical profiles are not experimental
validation of cell identity.

[Completed assessment](progenitor_crossover_accuracy_assessment.md): all 456
numerical gates and 1,429 independent checks pass at the unchanged limits.
