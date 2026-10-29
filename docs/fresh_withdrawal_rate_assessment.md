# Abrupt versus gradual withdrawal: completed assessment

**The rate of withdrawal changes chemical-state retention in two of the three preselected history contexts.** Histories 1101 and 1102 lose their low state after immediate or 1-unit withdrawal, but retain the low branch after 10-, 100- and 1,000-unit ramps. All schedules end at the same 1% coupling and receive the same 960-unit final observation window. History 1103 retains the low branch under every tested schedule.

[Registered design](fresh_withdrawal_rate.md), [results](../archive/study-runs/2026-10-14-fresh-withdrawal-rate/summary.json), [independent BDF review](../archive/study-reviews/2026-10-14-fresh-withdrawal-rate/review.json), [implementation](../embryo/fresh_withdrawal_rate.py).

## Design and scope

Reuse the first selected target in the untouched polarity background of each history, at both source timesteps: six fixed contexts nested within **three independent histories**. Start separately at each context's low and high stable equilibrium at full coupling. These are numerical equilibrium preparations, not new developmental histories or divisions.

Scale both incoming chemical supply and outgoing transport loss from full coupling to 1%. Test an immediate change and linear ramps lasting 1, 10, 100 or 1,000 model units. A waiting control remains at full coupling for 1,000 units before dropping immediately. Every schedule then holds at 1% coupling for 960 units. Neighbors remain clamped at their original concentrations; the system remains externally supported.

Integrate before and after the schedule change separately. Each solver carries its own first-interval endpoint into its second interval, so the independent methods do not share an intermediate numerical state. Final outcomes require stationary, locally stable chemistry and agreement with a stable final-context equilibrium. Retention means reaching the **low branch of the final context**, not retaining the original concentration values.

## Results

Both source clocks reproduce this table for low-state starts:

| Withdrawal schedule | History 1101 | History 1102 | History 1103 |
| --- | --- | --- | --- |
| Immediate drop | Switches high | Switches high | Retains low |
| Linear ramp, 1 unit | Switches high | Switches high | Retains low |
| Linear ramp, 10 units | Retains low | Retains low | Retains low |
| Linear ramp, 100 units | Retains low | Retains low | Retains low |
| Linear ramp, 1,000 units | Retains low | Retains low | Retains low |
| Wait 1,000 units, then immediate drop | Switches high | Switches high | Retains low |

**Every high-state control stays on the high branch**, under all schedules. All 72 trajectories settle and match a stable final equilibrium; no unresolved outcomes remain. Immediate-drop outcomes reproduce the prior accepted continuation assay.

The waiting control matters: waiting as long as the slowest ramp does not rescue histories 1101/1102. Maximum log drift during the waiting period is 2.46e-10. Thus the successful slow-ramp result is not explained by appreciable aging or relaxation at full coupling. The long-ramp and long-wait controls have equal total durations as well as equal final observation windows.

![Withdrawal schedules and final states](../archive/study-reviews/2026-10-14-fresh-withdrawal-rate/withdrawal-rate.png)

The figure shows fine-clock results, with identical classifications at the other source clock. Each row is one preselected context from one history; schedules and clock comparisons are nested interventions, not extra biological replicates.

## Mechanistic interpretation

The preceding continuation assay showed that the low equilibrium remains stable at 1% coupling and that no positive equilibrium fold was detected along the tested reduction. This experiment now shows that reaching that low equilibrium depends on the withdrawal schedule. In histories 1101/1102, a rapid change places the trajectory on a path toward the high attractor, whereas the tested slower changes let it reach the low attractor in the same final environment.

This is evidence for **rate-dependent, environmentally supported state retention**, rather than loss of the low equilibrium itself. It does not map the complete attraction basin or establish a unique critical ramp duration. The observed change between 1 and 10 units motivates further sampling; those values are not a universal threshold, and monotonic dependence on ramp duration has not been proved. History 1103's retention under immediate withdrawal also shows that the effect depends on the inherited context.

No inference of autonomous memory or a mechanism unique to polarity follows: these are selected polarity-associated contexts with fixed external support, not a matched comparison across all mechanical branches. Biological cell identities, inheritance and moving-system behavior remain separate questions.

## Numerical review

Three focused tests pass, covering schedule values, segment continuity, the stationary waiting control and zero-duration handling. All three source-timestep pairs agree on every final branch; maximum paired endpoint log discrepancy is 4.63e-6, below the registered 1e-3 limit.

DOP853 and Radau independently integrate every complete two-stage trajectory, with maximum log discrepancy 2.87e-10. A separate implementation reconstructs time-dependent full transport fluxes and reruns **all 72 trajectories with BDF**, preserving its own segment endpoints. Maximum BDF log discrepancy is 1.13e-9, below 1e-5; every final outcome agrees. Starts, segment joins, ramp-end states, endpoint records and stationary waiting behavior are verified. Source and parent-input hashes remain unchanged.

Production took 34.7 seconds with two one-thread CPU workers; review took 16.3 seconds. Original pending-review production status is preserved, while scoped acceptance is recorded separately here and in the assessment JSON. Manuscript and results ledger remain unchanged. No moving GPU kernel was changed.

## Next priority

Map the switching boundary across **withdrawal duration and final coupling**, using the same selected contexts and explicit near-boundary uncertainty handling. This would quantify how much environmental change a state tolerates, rather than equating stable-equilibrium existence with robustness. Extend the decisive result to other contexts and finite, evolving neighbors before making broader claims about developmental memory. No follow-up is launched here.
