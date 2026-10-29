# Moving equal-amount response: assessment

The low and high chemical preparations respond differently to the same signed activator amount in all three tested histories, even while chemistry and mechanics evolve together. This removes unequal absolute dose as the sole explanation of the earlier response difference. It supports state-and-context-dependent behavior, not an autonomous cell identity.

## Experiment and independent units

Histories 1101, 1102 and 1103 supply intact low/high mature preparations at model time 330. Each target receives ±10% of the smaller initial target activator amount within its history, so both preparations receive the same absolute signed amount. Twenty-four new original-GPU trajectories cover the two preparations, two signs and two timesteps (0.001875 and 0.0009375), ending at time 354. Twelve previously reviewed unperturbed controls are reused after input-hash and starting-state checks. There are **three independent existing histories**, not 24 independent replicates.

The primary response is the target's chemical amount difference from its own control, divided by the absolute delivered dose. Moving trajectories use each trajectory's time-dependent volume. The two-species waveform is compared over elapsed 0–6, with 0–24 secondary. The registered resolved-difference threshold is at least 0.01 and increases if numerical uncertainty requires it.

| History | Moving response separation, negative dose | Moving response separation, positive dose |
| --- | ---: | ---: |
| 1101 | 0.532321 | 0.531260 |
| 1102 | 0.532415 | 0.531338 |
| 1103 | 0.505797 | 0.505767 |

These are refined-timestep, time-weighted RMS differences over the primary window, in dose-normalized model units. Both signs resolve in every history, in moving and frozen arms, over both windows: all 24 nested comparisons pass the registered criterion.

High preparations have primary inhibitor peak gains of 1.543–1.638 per delivered activator amount; low preparations have gains of 0.000829–0.024832. All cells retain the same reaction law. Equal amount does not equalize relative dose, initial concentrations, geometry, or neighbors.

The maximum moving-versus-frozen target waveform difference is 0.001281 over the refined trajectories. Thus the response difference survives continued mechanics over this 24-unit window, but these results do not show that ongoing motion generates it. They do not establish invariance over longer windows, developmental stages, or new histories.

## Numerical review

All 24 trajectories and 12 timestep pairs pass their registered checks. Maximum full-path chemical log discrepancy is 1.060e-6; maximum dose-normalized waveform discrepancy is 1.728e-5 (limit 0.01). Relative volume and transport timestep discrepancies are 1.777e-9 and 6.232e-8. No unmatched observations occur.

Maximum recorded physical volume error is 1.052%; no clipping occurs. Saved CPU-prefix and exact-checkpoint-replay records pass. The separate saved-data audit verifies source/input/output hashes, initial compensated amount changes and unchanged non-target amounts, correspondence, positive chemistry, conservative transport, physical records, and independently reconstructs timestep errors, waveforms, gains, areas, endpoints and response classifications. BDF integrations independently check frozen pulsed and control trajectories. This audit checks CPU/GPU prefix and restart records; it does not rerun the full moving simulations independently.

The independent audit passes all 24 paths and 12 timestep pairs. Maximum BDF full-path log discrepancy is 1.022e-10; maximum dose-normalized frozen waveform discrepancy is 8.162e-08, below the registered 1e-5 bound. All 24 nested outcome comparisons reproduce from the saved arrays.

Production completed in 27,207.7 seconds (7 h 33 min). Data remain under `/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/moving-equal-amount-response`. The prerequisite frozen assay was reproduced on data4 after the data2 failure; this added no independent histories. See the [design](moving_equal_amount_response.md), [acceptance record](moving_equal_amount_response_assessment.json) and [audit](../archive/study-reviews/2026-10-17-moving-equal-amount-response/review.json).

## Next test

Cross chemical states with physical/neighbor contexts, using the same matched-amount response assay and unperturbed controls. Compare low/high target chemistry in each shared recipient context, with sham transfers, consistent amount accounting, and the qualified timesteps. This will test whether behavior follows the transferred state or the surrounding tissue, or depends on their interaction. It is the next step toward an operational definition of identity; a different response under different intact conditions alone does not establish cell-intrinsic memory or lineage commitment.

No new simulation is launched by this assessment. The optimized-backend qualification remains stopped. The manuscript and audited results ledger are unchanged.
