# Fresh-history post-exchange chemical response: completed assessment

**The selected exchanged cells have donor-nearer response waveforms as well as donor-nearer baseline chemistry in all three histories.** This holds for both ±10% activator pulses, both exact and amount-conserving exchanges, all four frozen endpoint contexts and both source timesteps. It is a relative similarity result, not behavioral equivalence or proof of autonomous identity.

[Registered design](fresh_cell_response.md), [saved results](../archive/study-runs/2026-10-14-fresh-cell-response/summary.json), [third-solver review](../archive/study-reviews/2026-10-14-fresh-cell-response/review.json), [implementation](../embryo/fresh_cell_response.py).

## What response means here

The baseline states are the settled chemical endpoints of the preceding exchange assay. Geometry, cell volumes and the conservative transport operator remain fixed. For each of the untouched, exact-swap and conservative-swap backgrounds, integrate an unperturbed continuation and apply a separate instantaneous ±10% activator pulse to each selected cell. Inhibitor is unchanged at the intervention. These are external doses; equal fractions need not be equal chemical amounts. Signed amounts are saved for each pulse.

For each species in the targeted cell, take the log ratio of pulsed concentration to its own unperturbed continuation and divide by the absolute log pulse factor. This produces a signed, continuous two-species response waveform. It separates perturbation response from different baseline concentrations; it does not remove the dependence of chemical kinetics on those concentrations.

Compare an exchanged cell's waveform with those of the unexchanged donor and unexchanged recipient, at the same pulse factor. Distances are time-weighted RMS values over both species. The primary interval is 0–60; 0–240 is a registered secondary interval. A reference separation >0.01 is required, and the donor/recipient distance advantage must exceed 0.001. These labels are descriptive, not statistical tests or cell categories.

## Findings

All selected cells have donor-nearer responses in every tested condition. Both source timesteps agree on every classification, and extending the comparison window does not change any label.

| Independent history | Contexts with donor-nearer responses under every tested pulse and swap | Donor distance / donor–recipient reference separation, primary window |
| --- | --- | --- |
| 1101 | All four | 0.0099–1.1281 |
| 1102 | All four | 0.0067–0.6047 |
| 1103 | All four | 0.0418–1.2666 |

Ranges use fine endpoints, both selected cells, both pulse signs and both swap methods. Those nested interventions do not increase the sample beyond **three independent histories**. There are 24 endpoint graphs, 72 unperturbed continuations and 288 pulse trajectories: 360 trajectories in total. On fine endpoints, each analysis window contains 96 nested exchanged-response comparisons.

In the primary interval, reference separations are 0.1581–0.1656, donor distances 0.00110–0.20575, and recipient distances 0.15887–0.24017. A donor distance greater than the donor–recipient reference separation is possible while still being smaller than the recipient distance. Thus several outcomes are **substantially changed responses that happen to be closer to the donor**, not faithful donor copies. Both windows should be retained: the longer window approximately halves RMS distances because it includes a longer quiet tail, while normalized distance ratios and classifications remain essentially unchanged.

All fine-clock pulse trajectories meet the existing sampled network-recovery criterion within the observation window: deviation from their own control remains below 10% of its initial value with at least 24 subsequent units observed. This is local recovery following small pulses, not recovery to the pre-exchange chemical arrangement or proof of indefinite stability.

![Response distances](../archive/study-reviews/2026-10-14-fresh-cell-response/response-distances.png)

Every point is below the equality line, meaning donor-nearer. Distance from the horizontal axis shows why this should not be called donor equivalence. Points are nested interventions and may overlap; they are not independent replicates.

## Verification and computational record

Six software tests pass across exchange and response code: pulse targeting and sign, time-weighted distance, reference-resolution/margin classification, amount accounting, pair-selection invariance and late-window exchange classification. Every baseline satisfies the registered stationarity and local chemical-stability gates. All twelve source-timestep pairs agree in both response windows.

DOP853 and Radau independently integrate all 360 trajectories. Maximum log discrepancy is 8.99e-9, below the 1e-5 gate. A separate implementation reruns **all 360 trajectories with BDF**, reconstructs pulse starts, doses, baselines and response distances, and checks classifications using the BDF waveforms. Maximum BDF log discrepancy is 8.99e-9; maximum normalized waveform discrepancy is 8.86e-9. All classifications agree. Source and parent-input hashes are unchanged before and after review.

Production took 48.2 seconds with two one-thread CPU workers; the third-solver review took 29.9 seconds. Production status remains the original pending-review record; scoped acceptance is recorded separately here and in the assessment JSON. This frozen, small-graph ODE assay does not modify the PyTorch/custom-CUDA moving backend. Manuscript and results ledger remain unchanged.

## Interpretation and next priority

The fresh-history evidence now extends from persistence of relative chemical roles, through access to different stable patterns after exchange, to donor-nearer responses to small perturbations. It still does not establish autonomous cell memory, inherited fate or biological differentiation. All cells share the same reaction law; their concentrations and coupling to neighbors can account for different responses without an additional identity variable. No mechanism unique to polarity is established by these results, since the feedback-off context also shows the effect.

The next controlled question is **how much dynamic signaling from neighbors contributes to the response**. Compare the intact network with neighbors clamped at the same background concentrations, preserving the target's baseline chemistry, transport coefficients and dose. Use a matched unperturbed continuation in each condition. This isolates the contribution of neighbors changing during the response; it does not remove their baseline input or test autonomous persistence. Broader context exchange and moving-geometry response remain later tests. No follow-up is launched by this assessment.
