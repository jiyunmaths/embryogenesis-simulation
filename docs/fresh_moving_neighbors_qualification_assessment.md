# Moving-neighbor qualification: completed assessment

**All 36 six-unit paths and 18 timestep comparisons pass the registered short-window qualification.** This is a numerical qualification of a mature-tissue intervention, not acceptance of long-term persistence, completed gradual withdrawal, or cell identity.

The study finished on 14 October 2026 at 23:31:38 America/New_York after 3 hours 3 minutes (10,981.9 seconds). Original execution status remains `completed_pending_review`; acceptance is recorded separately here and in the [machine-readable assessment](fresh_moving_neighbors_qualification_assessment.json). No longer run was launched by this review.

## Evidence checked

The [saved-data audit](../archive/study-reviews/2026-10-15-fresh-moving-neighbors-qualification/review.json) verifies every registered source/input hash and saved checkpoint/chemistry hash. It independently reconstructs conservative transport identities, graph spectra and all paired timestep errors from 1,476 observations; validates checkpoint timing, intervention schedules, IDs and chemical corrections; and compares every saved frozen control with an independent BDF integration. The audit code and results are retained in the same folder. The audit took 69.5 seconds.

All 36 recorded eight-step NumPy/GPU actual-start checks and correction-aware restarts passed. Every-step physical checks and eight-step exact replays are execution checks verified through the pinned runner and passing records; this saved-data review does not rerun those GPU trajectories. Boundary/connectivity and chemical positivity are independently checked at saved observations. The full qualification plan remains [unchanged](fresh_moving_neighbors_qualification.md).

| Numerical comparison | Largest discrepancy | Registered limit |
| --- | ---: | ---: |
| Paired chemical log concentrations | 0.00719281 | 0.01 |
| Paired polarity | 0.000014895 | 0.01 |
| Paired relative cell volumes | 3.64e-9 | 0.005 |
| Paired relative transport matrices | 2.54e-6 | 0.01 |
| Unmatched observations | 0 | 0 |
| Independent BDF versus saved frozen trajectories, maximum log error | 5.82e-09 | 1e-5 |

Largest saved transport amount-conservation residual: 1.11e-16; the limit is 1e-10.

The most sensitive comparison is low-state abrupt withdrawal in history 1101 (0.00719 log error), followed by history 1102 (0.00699). Both pass, but the largest error uses 72% of the permitted tolerance. This is not evidence of convergence over a longer window. Preserve the current tolerance and check these rapid transitions at an additional finer timestep before interpreting precise switching times or response amplitudes in a longer study.

## Short-window behavior

There are three independent histories, not 36 independent replicates. These paths use the polarity-only mechanical context. The target low/high labels describe deliberate initial preparations, not prescribed or demonstrated identities. Chemistry is reset on a mature t258 geometry, and the current results do not describe uninterrupted emergence from a zygote.

The table reports fine-clock target activator activities after six units. Separation is the root-mean-square difference of log activator and log inhibitor between the two prepared starts, not a classification of stationary attractors.

| History | Contact schedule | Low-prepared endpoint activator | High-prepared endpoint activator | Target log-RMS separation |
| --- | --- | ---: | ---: | ---: |
| 1101 | intact | 0.0306743 | 1.05401 | 2.66125 |
| 1101 | abrupt | 0.785762 | 1.00124 | 0.174042 |
| 1101 | ramp10 | 0.0155437 | 1.02685 | 3.25699 |
| 1102 | intact | 0.0310428 | 1.05353 | 2.65107 |
| 1102 | abrupt | 0.784219 | 1.00121 | 0.174465 |
| 1102 | ramp10 | 0.0157309 | 1.02671 | 3.24669 |
| 1103 | intact | 0.00133311 | 1.32628 | 5.20238 |
| 1103 | abrupt | 2.07232e-05 | 1.01189 | 8.87968 |
| 1103 | ramp10 | 0.000690568 | 1.16383 | 5.67034 |

* **Intact contacts:** the two preparations remain well separated in all three histories over this short window.
* **Abrupt reduction to 1%:** low-prepared targets in histories 1101/1102 undergo a large activator excursion, then approach the high-state concentration range. Their endpoints remain different at six units; neither convergence nor stable switching is established. History 1103 remains low and becomes more separated from its high preparation.
* **Gradual withdrawal:** low/high preparations remain separated in all three histories. At six units the ten-unit ramp still retains **40.6% of original contact permeability**, rather than the planned 1%. These paths cannot yet establish that slow withdrawal rescues the low state at the same final coupling.

Moving and frozen trajectories show similar qualitative short-window behavior. Their largest fine-clock discrepancy is 0.0771 in log concentration during abrupt withdrawal in history 1101 (about 8% multiplicative difference); the corresponding maximum is 0.0675 in history 1102. Other schedules/history combinations have maxima about 0.011–0.014. Thus mechanics has a measurable short-window effect, but these observations do not demonstrate that it changes the eventual outcome or becomes irrelevant over longer times.

[Response figure](../archive/study-reviews/2026-10-15-fresh-moving-neighbors-qualification/moving-neighbors-short-window.png) · [Vector version](../archive/study-reviews/2026-10-15-fresh-moving-neighbors-qualification/moving-neighbors-short-window.svg)

## Decision and next test

Accept the intervention implementation for the tested six-unit windows and parameters. Next, separately register a longer matched experiment that completes the ten-unit ramp and includes a common post-withdrawal observation period, alongside intact-contact controls. Keep the two source-clock comparisons and add finer-step checks around the sensitive abrupt transitions. Continue to distinguish finite-window separation from stationary bistability. No identity, inheritance, autonomous memory, or polarity-specific causation claim follows from this screen. The manuscript, results ledger, and README scientific claims remain unchanged.
