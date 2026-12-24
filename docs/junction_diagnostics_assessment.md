# Saved-junction diagnostic assessment

Completed 8 November 2026. The [registered diagnostics](junction_diagnostics.md)
separate two problems in the [moving-junction test](moving_junction_assessment.md):
introducing a small fourth phase lowers the discrete energy, while most of the
original angle discrepancy comes from the choice of measurement center. The
original physical qualification remains failed. These are material-reference
diagnostics, not embryo histories or biological differentiation results.

## Energy favors the extra phase in the tested junctions

All 24 prescribed insertion probes lower energy: four unseeded paths, three
saved times, and two Gaussian locations per state. The energy derivative ranges
from -0.01294 to -0.00808 model energy units per unit perturbation amplitude.
All derivatives agree with independent one-sided finite differences; the maximum
discrepancy at amplitude 1e-5 is 2.26e-9. Actual energy decreases also satisfy
the registered gates at amplitudes 1e-5 and 1e-4.

The perturbation adds a small fourth-phase fraction while reducing the other
three proportionally, preserving their local sum. Thus the energy decrease is
an admissible direction in the model, rather than a violation of its fraction
constraint. Removing the fourth phase from each of the four seeded endpoints
raises energy by 8.07e-5 to 8.28e-5. This supports an energetic explanation for
the observed growth and argues against solving it by a smaller timestep alone.

The predicted infinitesimal integrated fourth-phase growth rate is positive
for all 24 probes. At amplitude 1e-6, the maximum relative spatial discrepancy
between the predicted and evaluated rate is about 0.238%. This statement concerns
the small-amplitude limit: some larger-amplitude probes have a negative
integrated rate. The exactly absent phase stays absent because the mobility
vanishes there; that invariant boundary is not evidence of perturbation stability.

The planar controls do **not** show energy-lowering insertion. Their derivatives
are +0.01731 and +0.004367 at spacings 0.02 and 0.01. They are analytic planar
profiles, not newly relaxed discrete equilibria, and their one-dimensional energy
units should not be compared directly with the two-dimensional junction energies.
Their positive integrated mobility response does not contradict the positive
energy derivative along the prescribed proportional-insertion direction: these
are different directions in state space.

This is a verified local energy direction at the saved states. It is not a full
stability spectrum, an asymptotic bifurcation analysis, or proof of failure for
every tension combination. No macroscopic fourth domain or new cell is implied.

## Independent tangents largely resolve the angle discrepancy

The original method measures rays from the equal-fraction center. The new method
fits the three interfaces independently, without requiring their lines to pass
through that center. All 24 states are retained, including unresolved bands.

| Distance from the original center | Resolved states | Maximum angle error in resolved states |
| --- | ---: | ---: |
| 3–5 interface lengths | 24/24 | 0.470–0.523 degrees |
| 5–7 interface lengths | 12/24, fine grid only | 0.627–0.645 degrees |
| 7–9 interface lengths | 0/24 | Unresolved |

Unresolved bands lack sufficient retained contour points after boundary exclusion;
they are not silently replaced by a favorable fitting range. The common resolved
band's fitted junction lies 0.01231–0.01307 model lengths from the equal-fraction
center. This displacement explains much of the original 8.87–9.19-degree radial
angle discrepancy.

For the finest unseeded endpoint, the sharp prediction is
(92.866, 141.375, 125.759) degrees. The 3–5-length tangent fit gives
(92.576, 141.142, 126.282) degrees. Its fitted junction is
(-0.096717, -0.107977), compared with the equal-fraction center
(-0.101905, -0.119881). The three fitted lines are nearly concurrent, with
residual 0.000610 model lengths. This supports a measurement-origin explanation,
but does not establish independence from interface width or boundary placement.
It does not retroactively change the original registered radial gates.

## Verification and decision

The calculation completed in 0.785 seconds without integrating new trajectories.
All 29 focused tests pass. A fresh recomputation reproduces the saved report
exactly in 0.719 seconds; all 39 source/input pins and the saved artifact hashes
verify. The [review archive](../archive/study-reviews/2026-11-08-junction-diagnostics/)
contains the report, protocol, tests, source manifest and reproduction check.
Full outputs are at
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/junction-diagnostics-20261108`.

The next priority is a variational revision of the multiphase-junction energy
that preserves the calibrated binary-interface tensions. Test a proposed revision
against these energy probes and planar controls before another moving run.
Suppressing the extra phase through a clamp or vanishing mobility would conceal
the energetic issue. Retain independent tangent measurements in any future
prospectively registered junction qualification, with width/boundary checks.
Volume-constrained cells, packing, diffuse-contact reconstruction and developmental
integration remain gated. Production GPU mechanics and chemistry are unchanged.
