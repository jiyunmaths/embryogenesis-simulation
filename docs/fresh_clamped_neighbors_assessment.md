# Fresh-history response with clamped neighbors: completed assessment

**Changing neighbor concentrations modulates the response, but is not required for the donor-nearer response classification in the selected fresh-history cells.** Holding neighbors at their baseline concentrations preserves that classification across all three histories, all four mechanical endpoint contexts, both pulse directions and both exchange methods. This does not show that neighbor support is unnecessary: baseline chemical input remains present.

[Registered design](fresh_clamped_neighbors.md), [results](../archive/study-runs/2026-10-14-fresh-clamped-neighbors/summary.json), [third-solver review](../archive/study-reviews/2026-10-14-fresh-clamped-neighbors/review.json), [implementation](../embryo/fresh_clamped_neighbors.py).

## Intervention and comparison

Reuse the accepted intact response trajectories and their original baseline states. For each selected target separately, hold every other cell at its background activator and inhibitor concentrations. Only the target's two chemicals evolve. Its transport retains both the original concentration-dependent outflow and constant incoming chemical supply. Geometry, volumes, target chemistry, transport coefficients and fractional pulse doses are matched to the intact case.

This clamp is an externally maintained reservoir intervention. It removes dynamic changes in neighboring concentrations, not baseline neighbor input. No conservation of the target-plus-reservoir amount is assumed, and no claim about an isolated cell follows.

For each target/background, run an unpulsed continuation and separate ±10% activator pulses. Normalize the target's signed two-species log response against its own condition's control. Compare clamped and intact waveforms over the primary 0–60 window and secondary 0–240 window. Recompute donor/recipient comparisons using clamped reference responses throughout, with the previously registered separation and distance-margin criteria.

## Results

All selected exchanged-cell responses remain donor-nearer in the clamped condition. Both source timesteps and both comparison windows agree. The intact condition had the same labels. No case changes to recipient-nearer, ambiguous or uninformative.

Clamping does change the continuous waveforms. The table reports the distance between clamped and intact responses divided by the intact waveform RMS, expressed as a percentage for readability. Ranges cover fine-clock untouched, exact-swap and conservative-swap backgrounds, both selected targets and both pulse signs, in the primary window.

| Independent history | Relative waveform change across its four contexts | Donor-nearer classification after clamping |
| --- | ---: | --- |
| 1101 | 0.037%–11.922% | Retained in all tested exchanges |
| 1102 | 0.033%–13.566% | Retained in all tested exchanges |
| 1103 | 0.035%–10.844% | Retained in all tested exchanges |

These percentages measure waveform distance, **not the fraction of cell behavior explained by neighbors**. The observed range is small for some interventions and appreciable for others; no post hoc threshold of scientific importance is imposed. Detailed continuous values for both windows are retained in the results.

All fine-clock clamped baselines remain locally stable: the largest target-only Jacobian real eigenvalue is −0.5051. Maximum unpulsed log drift is 2.65e-10. Thus the observed response differences are not explained by appreciable baseline relaxation induced by the clamp in these cases. Every fine-clock clamped target meets the sampled recovery criterion within 240 units: deviation stays below 10% of the initial log pulse, with at least 24 further observed units. This is target recovery to its own clamped background, not recovery to the pre-exchange state or whole-network recovery.

## Evidence and numerical scope

Three independent histories remain the unit of evidence. Four contexts, two source timesteps, three chemical backgrounds and two targets produce 144 target/background settings. Each has one control and two pulses: **432 new two-variable trajectories**, alongside reused intact trajectories. They are nested interventions, not 432 independent developmental replicates.

Five software tests pass across the clamped and response modules. The clamped equations and target Jacobian block match the full-system equations when all other cells are fixed; the zero-contact case reduces to the reaction equations. Both source timesteps agree on every classification, with maximum absolute normalized waveform difference 6.87e-6, below the registered 1e-4 limit.

DOP853 and Radau independently integrate every new trajectory; maximum log disagreement is 5.19e-10. A separate implementation reconstructs the target flux by assembling the full concentration array with only the target changing, and reruns **all 432 trajectories with BDF**. Maximum BDF log discrepancy is 5.21e-10, maximum normalized waveform discrepancy 5.08e-9, and all BDF classifications agree. Waveform-change and donor/recipient metrics are independently reconstructed exactly to reported floating-point precision. Source and parent-input hashes remain unchanged.

Production took 38.9 seconds with two one-thread CPU workers; review took 27.9 seconds. Original pending-review production status remains preserved; acceptance is recorded separately here and in the assessment JSON. No PyTorch/custom-CUDA moving kernels were changed. Manuscript and results ledger remain unchanged.

## Interpretation and next priority

For the sampled pulses and selected cells, dynamic neighbor responses affect waveform shape but do not determine which reference response is nearer. The target's chemical state, reaction kinetics and fixed chemical environment are sufficient to retain the donor-nearer classification under this intervention. This is narrower than autonomous memory: the clamp continuously maintains the surrounding chemical concentrations that support the target.

The next causal test should cross **target starting chemistry and fixed chemical context**. For the same selected pair, test both initial states under each donor/recipient background input and transport-loss setting, including matched controls. This can distinguish local multistability within a fixed context from state differences that depend on distinct baseline neighbor environments. Keep this separate from autonomous isolation and from moving-geometry tests; changing context can itself cause baseline relaxation, which must be measured rather than normalized away. No follow-up is launched here.
