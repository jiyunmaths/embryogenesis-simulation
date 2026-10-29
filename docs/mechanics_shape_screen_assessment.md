# Mechanics and shape: completed local response screen

**Activity-dependent adhesion is the most useful next direction for moving
tests.** It initially increases contact-weight clustering in all three tested
histories and can be combined with moderate polarity to produce a small
positive elongation response. Adding strong activity-dependent tension gives
larger clustering rates, but also large initial volume responses and a
history-dependent shape response. None of these local derivatives establishes
actual sorting, persistent elongation or new cell identities.

The [registered screen](mechanics_shape_screen.md) evaluated 48 settings on
the mature feedback-off endpoints of histories 1101–1103 at both source
timesteps: 288 evaluations, **three independent histories**. All checks pass.
Computation took 190.6 seconds on CPU and wrote about 0.76 MB of compact
results. No new trajectories were integrated and no GPU job remains running
from this screen. The five-component decomposition is exact at a fixed state;
it is not a validated mechanics surrogate.

## What the local response shows

Starting Moran's I is −0.5223, −0.4957 and −0.4523: these tissues have neighboring
chemical differences, not positive spatial clustering. The respective lower
tails against 9,999 label permutations are 0.0056, 0.0130 and 0.0271. These are
descriptive, unadjusted spatial comparisons on three selected tissues, not
population-level evidence or causal tests of the coupling sweep.

The following changes are **instantaneous rates beyond the matched passive
control**, in model-time units. Chemical values and polarity are held fixed.

| Intervention applied alone | History 1101: change in I rate | History 1102 | History 1103 |
| --- | ---: | ---: | ---: |
| Tension, c_gamma=0.9 | +0.03862 | +0.01968 | +0.03621 |
| Adhesion, c_A=0.9 | +0.04073 | +0.03935 | +0.04180 |
| Polarity, chi=0.7 | −0.000124 | −0.000102 | −0.000128 |

Area-weighted I gives the same directional conclusions. Contact weights can
change without a single neighbor exchange, so this is evidence for an initial
change in the distribution of contact strengths, not physical sorting. Cell
centroid velocities and a continuous chemical-position moment are retained
separately. The polarity-only intervention increases that position moment
while slightly decreasing contact-weight I, illustrating why the measures
cannot substitute for one another.

Stronger activity-dependent tension reduces the existing axis ratio in
histories 1101 and 1102 and increases it in history 1103. The large rounding
response in 1101 dominates any small elongation contribution from adhesion
or polarity when strong tension is present. The response therefore does not
support a universal rule that stronger mechanical feedback creates a larger
axis. Initial axis ratios are approximately 1.431, 1.424 and 1.413; these axes
were already present before the intervention.

![Baseline-subtracted initial responses to each mechanical component.](../archive/study-reviews/2026-10-27-mechanics-shape-screen/mechanics-shape-screen.png)

## Candidates selected by the registered rule

The rule maximizes the smallest excess rate across the three fine-clock
histories. It selects two points; no parameter search was added after seeing
the answers.

| Candidate | c_gamma | c_A | chi | Minimum excess I rate | Minimum excess axis-ratio rate | Largest initial absolute relative volume rate |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Best minimum clustering response | 0.9 | 0.9 | 0.7 | +0.05919 | −0.04313 | 0.3024 per time |
| Best minimum elongation response | 0 | 0.9 | 0.35 | +0.03930 | +0.00004176 | 0.001565 per time |

The first point has positive material coefficients but a large initial volume
response. This is a derivative, **not** an observed 30% volume error or a
prediction of continued 30% growth per time. Pressure relaxation may alter it
quickly; a short physical-integrity check must precede any long continuation.

The second point is the preferred first moving candidate: it has positive
initial clustering and elongation responses in all histories, with a much
smaller volume response. Its elongation rate is small, so it is not evidence
that a large shape effect is likely. Maximum centroid speeds are approximately
0.00081–0.00083 length units per model time. Do not extrapolate these local
rates to a time of sorting or a final shape.

## Numerical assessment

- All six accepted source hashes match; physical geometry checks and all 288
  coefficient-positivity checks pass.
- Direct force evaluation matches the five-component representation to
  5.28e-15 maximum absolute error (limit 2e-12).
- All registered finite-difference checks pass at both perturbation sizes,
  with unchanged contact-cutoff support. These validate local derivatives,
  not finite-time integration at the stronger coefficients.
- All source-clock comparisons pass. Maximum discrepancy across measured
  rates is 7.74e-7 (limit 5e-5); for I it is 1.92e-7, and for axis-ratio rate
  8.48e-8. The source clocks are nested numerical checks, not additional
  biological histories.
- Twelve focused tests pass, including the frozen-gamma energy-gradient
  check, no-flux conservation, force decomposition, observable derivatives
  and invariance of Moran's I to uniform edge scaling.
- A [separate saved-result audit](../archive/study-reviews/2026-10-27-mechanics-shape-screen/review.json),
  without importing the assay code, checks hashes, raw-field shape covariance,
  spatial-statistic and shape derivatives from saved rate tensors, all parameter
  combinations, validation gates and source-clock comparisons. Its largest
  recomputed metric discrepancy is 2.38e-15. It does not rerun a full mechanics
  trajectory or independently reevaluate every phase-field force.

## Next decision

Proceed to a bounded moving test of **c_gamma=0, c_A=0.9, chi=0.35**, with
matched passive, adhesion-only and polarity-only controls. Preserve each
developed chemical state; allow chemistry, polarity, mechanics and dilution
to evolve. Check a short physical window before a long continuation, and
compare full-window timesteps from the same prepared states.

Track neighbor exchanges, I using both the original and evolving chemical
values, cell centroid movement, and late union-axis ratio/orientation. This
separates contact reweighting, chemical relabeling and physical sorting.
The optimized mature backend currently assumes constant adhesion; it cannot
run this intervention unchanged. Use the existing general matrix-adhesion
implementation with scoped numerical checks, or verify an exact
activity-dependent attraction optimization before using it. A broad surrogate
sweep remains conditional on separate surrogate validation.

Compact data:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/mechanics-shape-screen`.
The [machine-readable assessment](mechanics_shape_screen_assessment.json),
[configuration](mechanics_shape_screen_config.json) and
[audit script](../archive/study-reviews/2026-10-27-mechanics-shape-screen/review.py)
retain the full local responses. General spatial convergence, strong-coupling
long-time stability, sorting and persistent new axes remain open.
