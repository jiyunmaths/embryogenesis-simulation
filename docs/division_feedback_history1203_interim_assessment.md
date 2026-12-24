# History 1203: provisional feedback-withdrawal result

This preserved interim snapshot is superseded by the
[completed assessment](division_feedback_history1203_assessment.md).

All four OFF trajectories have finished. At the 6 November 2026 evening
review, 12 of 16 new independent CPU references had passed; the two refined-wave
Radau references were running and its two BDF references remained queued.
The final branch audits and registered factorial assessment had not run.
**This is a provisional saved-data review, not final scientific acceptance.**

[Registered comparison](division_feedback_history1203.md) ·
[Explicit backend transition](division_feedback_optimized_resume.md) ·
[Review evidence](../archive/study-reviews/2026-11-06-division-feedback-h1203-interim/status_review.json) ·
[Independent endpoint reconstruction](../archive/study-reviews/2026-11-06-division-feedback-h1203-interim/endpoint_review.json) ·
[Aggregate clock reconstruction](../archive/study-reviews/2026-11-06-division-feedback-h1203-interim/clock_review.json).

## Primary comparison

At the common t=16.2 entry, retain or withdraw N-dependent tension and adhesion
feedback, with or without a complete 32-to-64-cell division wave. All arms
retain earlier development under feedback. Polarity tension contrast remains
zero. This is one intervention background, history 1203, with nested branches,
timesteps and solvers; it adds no newly generated developmental history.

The metric groups cells into their 32 entry maternal families, volume-weights
family N concentrations, sums between-family conductances and excludes the
same original sister-family contacts in every arm. Positive Moran's I means
that connected families tend to have similar log N concentrations. Its value
can change through concentration changes or contact weights without sorting.

| Sister-excluded family Moran's I at t=24 | Fine timestep | Refined timestep |
| --- | ---: | ---: |
| Feedback ON, no division | 0.037532 | 0.037619 |
| Feedback ON, division wave | 0.231585 | 0.231602 |
| Feedback OFF, no division | -0.037856 | -0.037788 |
| Feedback OFF, division wave | 0.096372 | 0.096143 |
| Feedback-by-division interaction | **0.059826** | **0.060052** |

The interaction subtracts the OFF wave-minus-control difference from the ON
wave-minus-control difference. Both estimates exceed the registered 0.01
effect floor. Conservative timestep uncertainty is 0.000400772; five times
this is 0.00200386. The full solver uncertainty remains pending because four
reference endpoints are unfinished. An independent explicit double sum
reproduces the primary values within 8.4e-17.

The direction agrees with the accepted history 1202 interaction of
0.079217/0.079340. If the remaining checks pass, this supports a repeated
contribution of material feedback to division-associated contact organization
in two intervention backgrounds. It is not a population rate or evidence
that feedback is necessary for chemical differentiation.

## Chemical profiles and geometry

All arms show primary sustained coexistence beginning at t=17.55, confirmed
at t=18.60, at the 0.15 observation interval. Both wave arms have active
cytokinesis at onset and confirmation, with ten new births in that window.
Endpoints contain 16 N-high and 16 G-high cells without division, and 32 of
each after division. The allocations agree across all three classification
thresholds. Matched ON/OFF endpoint addresses have no category disagreements.

| Refined endpoint axis ratio | Feedback ON | Feedback OFF |
| --- | ---: | ---: |
| No division | 1.146009 | 1.145263 |
| Division wave | 1.072066 | 1.070024 |

Both division arms are rounder than their no-division controls. The ON/OFF
wave axis difference is about 0.19%. These results do not establish sorting,
an additional shape axis, autonomous identity or general daughter inheritance.

## Numerical status and remaining checks

All four per-path checks and 22 production checkpoint/original-arithmetic
probes pass. The resumed refined control agrees exactly with all seven retained
original-backend observations from t=20.7 through t=21.6 for the registered
chemical, volume, transport, polarity and axis measurements. The resumed
prefix's uncheckpointed mechanical extrema remain explicitly conservative
passing-screen bounds, not measured extrema.

The saved aggregate timestep reconstruction passes in both OFF branches,
including lineage, event-time and endpoint occupied-field comparisons.
Individual-cell trajectory qualification remains false: no-division has two
transient threshold-disagreement records and the division wave has seven,
despite homologous log errors below 0.01. The reused ON-wave failure also
remains in force. Endpoint allocation agreement does not remove these failures.

The remaining acceptance steps are completion of all 16 references, independent
native-state/solver and branch audits, and the registered factorial assessment
using all reference endpoints. No new simulation or parameter change was
launched by this review.
