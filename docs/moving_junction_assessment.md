# Moving asymmetric junction: numerical pass, physical qualification failure

All eight registered paths and the final audit completed in **1,242.51 seconds
(20 minutes 43 seconds)**, finishing on 8 November 2026 at 08:12 EST. No worker
failed operationally. Numerical/refinement checks pass, but **none of the eight
paths passes the full physical qualification**. Do not proceed to developmental
integration or treat the earlier planar material screen as multicell acceptance.

## Registered outcomes

| Gate | Result | Registered limit |
| --- | --- | --- |
| Numerical paths | 8/8 pass | Bounded simplex, energy descent, fixed boundary and reference/restart gates |
| Four timestep comparisons | All pass; maximum field difference 4.36e-7, angle difference 3.17e-6 degrees | 0.002 field; 0.5 degrees |
| Four mesh comparisons | All pass; maximum field difference 0.013547, angle difference 0.28711 degrees | 0.03 field; 2 degrees |
| Junction displacement | All pass: 0.1524–0.1563 model lengths | At least 0.05 |
| Final position | All pass: distance 0.01037–0.01057 from sharp target; about 7.2% of initial error | At most 0.03 and 25% of initial error |
| Late stationarity | Unseeded 4/4 pass; seeded 0/4 pass | Maximum phase rate <=0.001 throughout t=5–6 |
| Sharp-reference angles | 0/8 pass: maximum errors 8.87–9.19 degrees | At most 5 degrees at both readout radii |
| Radial readout agreement | 0/8 pass: 3.09–3.20 degrees | At most 2 degrees |
| Fourth-phase stability | Unseeded 4/4 pass; seeded 0/4 pass | Zero branch <=1e-12; seeded growth <=1.01x initial peak |

All eight saved-endpoint NumPy/accelerated comparisons pass, with maximum field
error 5.97e-14 and exact split-step restarts. These are controlled two-dimensional
junction calculations, not cells or independent embryo histories. Zero
new developmental histories are added.

## The angle mismatch persists after relaxation

The finest unseeded path at the finer timestep ends with these angles:

| Interface-ray pair | Sharp prediction | Radius 4 delta | Radius 6 delta |
| --- | --- | --- | --- |
| First / second | 92.866 degrees | 83.718 degrees | 86.899 degrees |
| Second / third | 141.375 degrees | 144.893 degrees | 143.569 degrees |
| Third / first | 125.759 degrees | 131.389 degrees | 129.532 degrees |

The largest inner-radius discrepancy is 9.148 degrees and the outer-radius
one is 5.967 degrees: the failure is not confined to one measurement circle.
The unseeded endpoint phase rate is approximately 6.03e-5, and the first
inner-radius angle changes by less than 0.001 degrees between t=5 and t=6.
Merely extending these unseeded trajectories is therefore not a supported remedy.

The tested timestep and grid changes are much smaller than the angle discrepancy.
This identifies a reproducible finite-interface/readout/boundary or constitutive
issue; it does not yet distinguish those causes. The circles measure ray
separations around the equal-fraction center, not independent local tangent
forces. A junction can approach the predicted position without satisfying the
registered angle requirement. Two meshes at fixed interface width do not test
the sharp-interface limit.

## A seeded extra phase grows near the junction

All exactly unseeded paths keep the fourth phase at zero. This is not sufficient
stability evidence: the pair mobility vanishes when a phase is exactly absent.
The perturbation test reveals behavior the invariant zero-phase branch cannot.

In every seeded path, the fourth-phase peak rises from approximately 0.001 to
0.00765–0.00768, an increase of **7.68–7.70 times**. The maximum occurs at the
endpoint. This is still a small local fraction (about 0.77%), not a new cell or
macroscopic fourth domain. Its peak lies about 0.035–0.037 model lengths from
the final junction.

A separately labeled saved-field diagnostic finds that the spatial integral of
this fraction also increases: about 3.43x on the coarse grid and 3.47x on the fine
grid. Thus the peak increase is accompanied by a net increase of represented
fourth phase; it is not only a narrower peak. This is a geometric phase integral,
not a conserved chemical amount. The diagnostic does not identify the energetic
cause or prove asymptotic instability.

Seeded late maximum rates are 0.00112–0.00138, above the stationarity limit.
The same behavior survives timestep and mesh comparisons. Stability of the
previous planar interfaces did not extend to this moving junction test.

## Decision and next priority

Close this bounded test as **numerically accepted but physically unqualified**.
Keep the registered failures; do not relax angle/seed gates or automatically
lengthen the horizon. Pause advancement to asymmetric volume-constrained
cells and packing until the junction issue is understood.

The next inexpensive diagnostic should use the saved near-stationary junction:

1. Evaluate energy changes and the constrained force response to small positive
   fourth-phase perturbations. This can distinguish an energy-lowering direction
   from a transient or discretization/mobility issue, without another long run.
2. Measure interface tangent directions independently of the equal-fraction
   center and compare them with the registered radial readouts. Then use a
   controlled interface-width/boundary check if the discrepancy remains.

These are follow-up recommendations, not new registered results. No such
perturbation or width study was launched during this review. Contact extraction
from evolving fields and physical transport calibration remain separate blockers.
Production mechanics and chemistry are unchanged.

## Verification and provenance

Original data: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/moving-junction-20261108`.

Fresh saved-field reconstruction reproduced the complete original audit exactly
except its timestamp in 11.47 seconds, verified all eight source pins and saved
artifact hashes, and found no failure files. The 22 focused tests were rerun and
passed. This reconstructs saved readouts and registered gates; it does not repeat
all integration steps. Original trajectories, reports and thresholds are unchanged.

The [review archive](../archive/study-reviews/2026-11-08-moving-junction/)
contains the original audit, protocol/status, verification, source manifest and
post hoc [seed diagnostics](../archive/study-reviews/2026-11-08-moving-junction/seed_diagnostics.json).
See the [registered protocol](moving_junction.md) for definitions and gates.
