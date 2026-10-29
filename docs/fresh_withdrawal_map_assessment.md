# Withdrawal duration and final coupling: completed sampled map

**State retention depends jointly on how far coupling is reduced and how quickly it changes.** This map extends the earlier 1%-coupling experiment across seven final coupling strengths, while retaining the same three preselected history contexts. It is a sampled outcome map, not an exact critical-rate curve or full attraction-basin reconstruction.

[Registered design](fresh_withdrawal_map.md), [results](../archive/study-runs/2026-10-14-fresh-withdrawal-map/summary.json), [independent segmented BDF review](../archive/study-reviews/2026-10-14-fresh-withdrawal-map/review.json), [implementation](../embryo/fresh_withdrawal_map.py).

## Design

For each history, use the first selected target in the untouched polarity context, at both source timesteps. Start independently from both stable full-coupling equilibria. Test linear-ramp durations 0, 1, 3, 10, 30 and 100 model units, crossed with final coupling fractions 0.001, 0.003, 0.01, 0.03, 0.1, 0.3 and 1. Duration zero is abrupt; final fraction one is a no-change control. Every trajectory has a 960-unit hold after reaching the final coupling.

Both chemical input and outgoing transport loss scale together. Neighbor concentrations remain externally clamped. Low retention means reaching the lower stable equilibrium of the final context, not maintaining unchanged concentrations. This assay neither separates incoming from outgoing transport effects nor removes baseline environmental support.

The grid contains 42 schedules per starting branch per numerical context: **504 trajectories nested within three independent histories**. Parameters, starts, clocks and cells do not add independent histories. These are the same selected contexts used in the previous rate test, not a new cohort or all mechanical branches.

## Sampled retention results

The table lists the **shortest tested ramp duration that retains the low branch**, in model units. A zero means abrupt withdrawal already retains it. These values are not estimated exact thresholds; untested durations may succeed sooner.

| Final coupling (% of original) | History 1101 | History 1102 | History 1103 |
| --- | ---: | ---: | ---: |
| 0.1% | 100 | 100 | 0 |
| 0.3% | 30 | 30 | 0 |
| 1% | 10 | 10 | 0 |
| 3% | 0 | 0 | 0 |
| 10% | 0 | 0 | 0 |
| 30% | 0 | 0 | 0 |
| 100% | 0 | 0 | 0 |

All high-state controls retain the high branch. All trajectories settle and match a stable final equilibrium; there are no unresolved cases. Both source clocks agree on every outcome. No-change controls preserve their starting branches, and the overlapping 1%-coupling schedules reproduce the previous accepted assay.

Histories 1101/1102 share the sampled map. At 1% final coupling, 3 units still loses the low state while 10 units retains it. At 0.3%, the adjacent sampled change is from loss at 10 to retention at 30; at 0.1%, from loss at 30 to retention at 100. In contrast, abrupt reduction to 3% or higher retains low in those contexts. These brackets describe tested schedules, not proof of one monotonic critical boundary between them.

No reversal from low retention back to high switching occurs as duration increases along any sampled row. This finite-grid observation does not establish continuous monotonicity.

![Sampled low-state retention map](../archive/study-reviews/2026-10-14-fresh-withdrawal-map/withdrawal-map.png)

Each square is a tested schedule. The figure shows finer-clock low-start outcomes, with identical labels at the other source clock. It does not interpolate between samples. High-start controls, which remain high throughout, are retained in the underlying results.

## Interpretation

The earlier equilibrium continuation established that both stable branches exist at the final positive coupling strengths. This experiment measures whether a state prepared at full coupling reaches the low or high branch after a specified change. Stronger withdrawal can therefore require a slower route to retain the low branch even though that equilibrium has not disappeared.

This supports conditional, history-dependent robustness of chemical states under an externally maintained environment. It does not establish autonomous memory, biological identities, inheritance, or behavior under moving geometry. The contexts originate from polarity-associated branches, but this assay has no cross-branch comparison and cannot establish polarity necessity.

## Verification

Three focused tests pass, including the full grid size, schedule endpoints, no-change controls and exact reproduction of the prior 1% integrator on a reference problem. DOP853 and Radau each carry their own ramp endpoint into their own final-hold integration. Source-clock comparisons require identical labels and endpoint log discrepancy below 1e-3. The independent review reconstructs full transport fluxes and reruns every two-stage trajectory with BDF, rather than importing the production integrator.

All **504 BDF trajectories** pass with maximum log discrepancy 1.84e-07, below 1e-5, and every BDF outcome agrees. Maximum DOP853/Radau discrepancy is 5.13e-09; maximum coarse/fine endpoint log discrepancy is 4.63e-06. Input and source hashes remain unchanged. Production took 179.9 seconds with two one-thread CPU workers. Review elapsed time was 105.6 seconds, including waiting for completed cases; it overlapped production.

Original pending-review production records remain preserved; scoped acceptance is recorded separately. Manuscript and results ledger remain unchanged. No moving GPU kernel was altered.

## Next priority

The coarse switching map is complete. The next major causal step is to **replace the externally maintained neighbor environment with finite, evolving chemical support**, using these fresh histories and matched intact/clamped controls. This asks whether the surrounding system can sustain the apparent memory itself. Exact critical-duration refinement and larger context samples remain useful, but should not substitute for testing the maintained-reservoir assumption. No follow-up is launched here.
