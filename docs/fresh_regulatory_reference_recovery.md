# Fresh regulatory pilot: independent chemistry reference recovery

This is a separate CPU-only accuracy study of the completed history-1201,
feedback-off GPU trajectories. The original pilot and its four failed
Radau/BDF comparisons remain failed. See the
[original assessment](fresh_regulatory_pilot_assessment.md).

## Fixed experiment

Reuse both saved native geometry histories, all 31 conservative division maps,
the original one-cell initial amounts, inherited secretion and uptake capacities,
and unchanged N/G/F amount equations. No GPU evolution, new history, feedback
branch, duration extension, noise injection, changed classification or change to
the physical model is authorized by this reference study.

Use a crossed numerical design:

| Setting | Values |
| --- | --- |
| Saved GPU clocks | 0.000234375, 0.0001171875 |
| Independent stiff solvers | Radau, BDF |
| Relative / concentration-scaled absolute tolerance | 1e-11 / 1e-13; 1e-12 / 1e-14 |
| Maximum adaptive step | 0.01875; 0.0046875 |
| CPU workers | 4, one numerical-library thread each |

There are sixteen complete integrations. Both maximum-step settings use **every
native geometry knot** in piecewise-linear interpolation, with no thinning or
smoothing. An adaptive solver may cross those knots; the maximum-step comparison
tests sensitivity to such crossings and accumulated integration error. It is
not a proof of exact integration at each knot. Every division ends an integration
epoch; zero-duration epochs return the unmodified state. An analytic Jacobian
is checked against complex-step derivatives before launch.

## Unchanged gates and bounded interpretation

Each integration must have positive finite chemistry at native samples and
internal accepted steps, ligand-budget residual <1e-8, event-amount residual
<1e-10, birth concentration log discrepancy <1e-7, event-volume discrepancy
<1e-7 and online/reference log discrepancy <0.001. Retain the original
conservative capacity maps and verify the source event ordering and volumes.

Compare chemistry on **all native knots**, not merely the 161 observations.
At each saved geometry, require every pair among the eight new reference paths
to differ by <1e-5 in maximum absolute log concentration. This includes solver,
tolerance, maximum-step and crossed comparisons, and is at least as strict as
the original required solver/tolerance checks. Compare old references with the
new ladder diagnostically; their known failures are not hidden or relabeled.

Passing requires a separate saved-data review of hashes, all-knot comparisons,
event conservation, online/reference correspondence and profile readouts.
Source equations, input arrays, thresholds, tests and environment are pinned
before execution; the original attempt is never overwritten. New data go to
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/fresh-regulatory-reference-recovery`.

If the fixed ladder fails, retain that failure and diagnose its location rather
than relaxing a threshold or automatically expanding the cohort. A passing
recovery can support scoped aggregate measurements on these two GPU paths.
It cannot repair their separately failed cell-specific trajectory criterion,
provide replication beyond one history, establish sorting, or create an
inheritance test: mothers in this developmental window remain intermediate at
division. The remaining 22 cohort paths are not launched by this coordinator.
