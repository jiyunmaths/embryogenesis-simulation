# Moving-neighbor abrupt-withdrawal refinement: assessment

**Both sensitive cases pass the tighter same-state timestep screen.** The study completed on 15 October 2026 at 00:16:50 America/New_York, after 975.98 seconds (16 minutes 16 seconds). This accepts only the six-unit abrupt-low windows in histories 1101 and 1102. Original execution status remains pending review; this separate assessment records scoped acceptance.

## Numerical result

| History | Earlier coarse/fine maximum log error | New fine/refined maximum log error | New endpoint log error | New peak elapsed time |
| --- | ---: | ---: | ---: | ---: |
| 1101 | 0.00719281 | 0.00189570 | 0.00023421 | 3.30 |
| 1102 | 0.00699426 | 0.00189954 | 0.00022263 | 3.15 |

New errors are below the prospectively fixed 0.005 limit and smaller than the earlier comparison. The worst discrepancy is approximately 0.19% in multiplicative concentration terms and uses 38% of the tighter tolerance. It peaks during the rapid chemical excursion, then decreases substantially by the endpoint. Relative transport error is at most 7.18e-8, relative volume error 2.84e-9 and polarity discrepancy 6.61e-6; there are no unmatched observations.

The new comparisons start from byte-identical prepared arrays, including phase carry, chemical correction, lineage arrays, polarity and withdrawal metadata. Only the declared numerical clocks change. The previous comparisons also differed in inherited source states, so the roughly 3.7–3.8-fold error reduction must not be interpreted as an empirical convergence order.

## Review

The [saved-data review](../archive/study-reviews/2026-10-15-fresh-moving-neighbors-refinement/review.json) checks all registered input/source hashes and produced array hashes, compares every non-metadata prepared checkpoint field byte-for-byte, verifies metadata changes are restricted to the declared clocks, independently recomputes paired errors and conservative transport identities, and checks frozen chemistry against BDF integrations. BDF disagreement is at most 5.82e-9 in log concentration, below 1e-5. Saved transport conservation residuals are at most 6.94e-17.

Both recorded eight-step independent NumPy/GPU actual-start checks and exact restart checks pass. Every-step physical gates and exact GPU replay remain recorded execution evidence, not trajectories rerun by this audit. Saved chemistry positivity, correspondence, boundary and connectivity checks also pass. See the [registered plan](fresh_moving_neighbors_refinement.md) and [machine-readable acceptance](fresh_moving_neighbors_refinement_assessment.json).

## Scientific interpretation

The large activator excursion after abrupt withdrawal remains present at the finer timestep. Target activator activities at elapsed six are 0.785840 and 0.784297 in histories 1101 and 1102, respectively. This supports numerical robustness of the short transient, not proof that either target has settled into a stable high state. No additional history, completed gradual ramp, persistent identity, or biological function has been tested.

## Next decision

Proceed to separately register the longer moving/frozen comparison: intact and abrupt schedules through elapsed 60, and the ten-unit ramp through elapsed 70, giving each schedule 60 units at its final permeability. Compare both common elapsed time and time since withdrawal completion. Use dt=0.001875 and 0.0009375 with matched starting states and full-horizon checks; qualification of these two short cases does not automatically qualify every schedule or later time. Keep actual-start checks for all cases and explicitly check the ramp endpoint. Treat sustained separation or convergence as finite-window outcomes, not stationary bistability.

No longer run was launched in this review. README scientific claims, manuscript and results ledger are unchanged.
