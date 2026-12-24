# Single-condition formation accuracy refinement

The [prospective random-heterogeneity matrix](random_formation_assessment.md)
completes all conditions with matching classifications but one failed transient
path comparison. This [registered numerical follow-up](formation_refinement_protocol.json)
refines only shared transport, sigma=2.5%, seed 11005.

Integrate the cue (0–10) and natural-input continuation (10–100) independently
with BDF and Radau, both at rtol=1e-13 and atol=1e-16. That is **four new segment
integrations / two new trajectories**. Start from the original uniform state
and exact saved cue vector; do not reuse one method's time-10 state for the
other. Keep maximum step and observations 0.25, full ligand dynamics, all
kinetics and physical inputs fixed. Keep every numerical/readout limit,
including normalized path 1e-7, positive-log error 1e-5 and late window 80–100.
Neither original method is assumed exact.

Use the parameterized formation runner's existing integration and observation
functions; a numerical-refinement wrapper composes the completed matrix with
580 original segment references. Registration contains exact per-segment solver
overrides; the base protocol still describes the unchanged prior matrix.
Evaluate 584 segments / 292 trajectories but report only four new integrations.
The original failed dataset, receipts and source snapshots remain immutable.

Recompute every original gate and formation/profile summary on the composed
matrix. Independently reconstruct all gates and outcomes, verify all reused
links and source hashes, and compare each original method's complete path with
its refined counterpart as convergence diagnostics. Those diagnostic changes
are not extra acceptance thresholds and must not be used to waive the original
failure. A successful corrected matrix does not retroactively qualify the old
transient trajectory.

Check classifications and population summaries against the original matrix and
report any difference; unchanged outcomes are not forced by an acceptance rule.
Stop after this one refinement even if numerical convergence fails. No new
amplitude, seed, duration, cell number, kinetic change, mechanistic claim or
experimental comparison follows automatically.

```bash
python -m benchmarks.stage_response.refine_formation --protocol docs/formation_refinement_protocol.json --output /new/immutable/root --execute
```
