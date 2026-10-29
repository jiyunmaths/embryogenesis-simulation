# Dense division-geometry replay assessment

The recovered follow-up **passes the registered bounded numerical screens**. Both GPU geometry paths reproduce exactly:
all 82 old observations, all 32 event audits and both complete endpoint states
match the accepted inputs. Denser recording changed neither mechanics nor the
division schedule. The prior sparse replay remains failed.

The [registered study](extracellular_geometry_refinement.md) reuses **one history
(1101)**. Two clocks, two chemical preparations and the control/sampling branches
are nested comparisons, not independent histories. The extracellular capacity
is the declared proxy E=0.1 V; chemistry is replayed on prescribed geometry and
does not feed back onto mechanics. Initial N/G/F profiles are transplanted into
a mature geometry at physical time 258, followed through 16-to-32 cleavage to
time 270. The near-uniform and patterned preparations answer different questions.

## Recovery and provenance

The first CPU attempt stopped on a roundoff-sized negative conductance at a
vanishing edge. The [documented repair](extracellular_geometry_recovery.md) uses
convex linear interpolation instead of slope-form subtraction. It changes no
model equation, acceptance limit, timestep, preparation or horizon, and does not
clip conductances. All original files remain intact. All twelve CPU jobs were
regenerated in `chemistry-recovery`; no GPU rerun was needed. Against the ten
previously completed cases, the largest saved-path change is
7.94e-12 in log concentration.

The independent audit is unchanged: it reconstructs geometry separately using
`numpy.interp`, solves concentration equations with dilution, and checks ligand
production/loss balances and division maps. The focused suite passes 110 tests;
two opt-in CUDA component tests are skipped. The actual GPU path and endpoint
reproduction checks passed separately.

## Numerical checks

| Replay | Radau/BDF max log | Finest midpoint max log | Independent concentration max log | Result |
| --- | ---: | ---: | ---: | --- |
| fine_near_uniform_division_only | 3.09e-07 | — | 3.27e-08 | Pass |
| fine_near_uniform_moving | 6.12e-08 | 5.31214e-05 | 7.69e-09 | Pass |
| fine_patterned_division_only | 2e-15 | — | 1.68e-14 | Pass |
| fine_patterned_moving | 3.61e-09 | 4.93236e-05 | 3.31e-10 | Pass |
| refined_near_uniform_division_only | 3.04e-07 | — | 3.13e-08 | Pass |
| refined_near_uniform_moving | 6.13e-08 | 7.90084e-05 | 7.69e-09 | Pass |
| refined_near_uniform_moving_s2 | 2.58e-08 | — | 3.14e-09 | Pass |
| refined_near_uniform_moving_s4 | 1.39e-08 | — | 1.77e-09 | Pass |
| refined_patterned_division_only | 1.33e-15 | — | 1.61e-14 | Pass |
| refined_patterned_moving | 3.6e-09 | 7.33951e-05 | 3.29e-10 | Pass |
| refined_patterned_moving_s2 | 1.07e-09 | — | 1.98e-10 | Pass |
| refined_patterned_moving_s4 | 2.62e-09 | — | 3.48e-10 | Pass |

The midpoint steps are 0.01875, 0.009375 and 0.0046875. The largest finest-step
error is **7.90084e-05**, against the unchanged **0.001** limit.
Maximum independent concentration error is 3.27e-08,
event amount error 6.13e-16, continuous ligand-budget
residual 3.25e-14, and frozen-equivalence error
1.2e-10. Their limits are 1e-5, 1e-10, 1e-8 and 1e-5.

| Comparison | Preparation | Maximum log discrepancy | Result |
| --- | --- | ---: | --- |
| source_clock | near_uniform moving | 0.00658932 | Pass |
| source_clock | near_uniform division_only | 1.19416e-12 | Pass |
| snapshot_0075_015 | near_uniform  | 0.00513521 | Pass |
| source_clock | patterned moving | 0.00177745 | Pass |
| source_clock | patterned division_only | 2.44249e-15 | Pass |
| snapshot_0075_015 | patterned  | 0.0037711 | Pass |

The common-sample comparison limit is **0.01**. Both sides of all division
events are retained. Agreement at these spacings is a bounded accuracy screen,
not proof of an asymptotic convergence order or of arbitrary sampling accuracy.

| Diagnostic | 0.15 vs 0.3 spacing | Adding measured event graphs at 0.3 | Final moving vs division-only |
| --- | ---: | ---: | ---: |
| near_uniform | 0.0190255 | 0.171291 | 5.21477 |
| patterned | 0.0110757 | 0.0137138 | 0.348038 |

These diagnostics use maximum absolute log concentration differences. They are
not substitute acceptance gates; the event-graph diagnostic changes the former
assumption that division graphs could be inferred across sparse snapshots.
Both 0.15-versus-0.3 differences still exceed 0.01, although the registered
0.075-versus-0.15 comparisons pass. Adding the measured event graphs at fixed
0.3 spacing changes the near-uniform trajectory by about 0.171 log units.
Event resolution therefore matters independently of the chemistry timestep;
passing mechanics-clock agreement alone would not have detected this issue.

## What the profiles show

The refined-clock, dense-geometry reference gives the following descriptive
profiles at the declared 0.2/0.8 N thresholds with the G condition also applied:

| Preparation and geometry | N-high | G-high | Intermediate | Same initially resolved profile / eligible descendants | SD(log N) |
| --- | ---: | ---: | ---: | ---: | ---: |
| near_uniform_division_only | 18 | 14 | 0 | 0/0 | 2.9166 |
| patterned_division_only | 18 | 14 | 0 | 32/32 | 3.0704 |
| near_uniform_moving | 16 | 16 | 0 | 0/0 | 2.9279 |
| patterned_moving | 18 | 14 | 0 | 32/32 | 3.1746 |

A 0/0 entry means that the near-uniform preparation had no initially resolved
profiles; it is not a failed-retention count. The full 0.15/0.85 and 0.25/0.75
threshold checks are retained in the JSON. Patterned-start retention and the
moving near-uniform counts agree at all three threshold settings and both
mechanics clocks. In the near-uniform division-only control, the stricter
0.15/0.85 setting gives 16 N-high, 14 G-high and two intermediate profiles;
its 18/14 count is therefore threshold-dependent. Daughter profiles are compared with
their initial maternal profiles after the entire 12-unit window, not merely
with copied concentrations at birth. Counts alone do not measure differences
in expression amplitude or response: the patterned moving/control endpoints
differ by about 0.348 in maximum log concentration despite retaining the same
profile counts.

This supports a bounded formation-versus-retention observation in the regulatory
comparator under recorded division geometry. It does not establish committed
identity, autonomous memory, population-level inheritance, biological transport
accuracy, or development from a zygote under the regulatory equations. The
endpoint is not assumed to be a steady state. Receptor/polarity inheritance and
physical extracellular spaces remain prescribed rather than validated.

The next implementation test is online amount-based chemistry over this same
division window, initially with mechanics independent of the regulatory circuit,
compared against this reference. A declared chemistry-to-mechanics law and its
controls are a separate scientific intervention; do not infer that feedback has
already been tested here.

GPU recording: 26.7 minutes. Recovered CPU chemistry:
177.0 seconds. Independent audit: 281.6 seconds.
Geometry output is compact; existing large checkpoints were read, not duplicated.

[Machine-readable assessment](extracellular_geometry_refinement_assessment.json) ·
[Independent review](../archive/study-reviews/2026-10-28-extracellular-geometry-refinement/review-recovery.json).
