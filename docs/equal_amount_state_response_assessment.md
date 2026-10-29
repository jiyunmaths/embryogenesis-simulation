# Equal-amount response: frozen-stage assessment

**The response difference survives matching the absolute delivered activator amount in all three histories.** Thirty frozen trajectories, each integrated with DOP853 and Radau, pass; an independent BDF audit of all thirty also passes. Production took 4.05 seconds and the audit 1.87 seconds. This is scoped frozen-response acceptance, not moving-tissue or cell-autonomy acceptance.

## Scientific result

Both preparations receive identical signed amounts within each history: ±5% and ±10% of the smaller initial target amount. Primary waveforms are target amount changes from each preparation's own control, divided by the common absolute delivered amount. Thus this comparison does not normalize by different preparation-specific fractional doses. The primary window is 0–6; the secondary is 0–24.

| Independent history | Primary low/high response distance, range over four doses | Result |
| --- | ---: | --- |
| 1101 | 0.531172–0.532235 | All four signed doses resolved |
| 1102 | 0.531251–0.532330 | All four signed doses resolved |
| 1103 | 0.505621–0.505650 | All four signed doses resolved |

All 24 history/dose/window comparisons exceed the registered 0.01 resolution threshold and agree across the two production solvers and BDF. Those comparisons are nested within three histories; they are not 24 independent replicates. The 5%/10% dose-normalized results are close, with small sign/amplitude differences. That is a two-dose robustness check, not a proof of linearity or a comprehensive dose-response curve.

High preparations show larger inhibitor amount responses: primary normalized inhibitor peak gains are about 1.54–1.64, versus 0.000834–0.02484 in low preparations. Target activator peaks in the high preparations reach about 1.13–1.17 times the delivered amount, whereas the low preparation's peak includes the imposed input and is approximately one. These gains use nondimensional model amounts; they are not biological measurements. They use a different normalization from the prior fractional-log assay, so numerical gain values should not be compared directly between assays.

The earlier behavioral difference therefore cannot be explained solely by unequal absolute pulse size. However, matching amount does not match baseline concentrations, relative dose, tissue geometry or neighbors. The result remains a state-and-context-dependent response difference, not proof that a cell has acquired an autonomous identity. All cells still share the same reaction law.

## Numerical review

Twelve unit tests pass for amount conservation at the intervention, unchanged non-target entries, positivity, signed dose normalization and output-path selection. All source histories/arrays are checked against the accepted prior review. Independent BDF integrations have maximum full-path log discrepancy 1.022e-10; maximum dose-normalized target waveform discrepancy is 1.02e-07, below 1e-5 and far below the measured response separations. The audit reconstructs pulses and common dose references, rechecks target correspondence/conservative transport, and recomputes distances and classifications. No thresholds were changed.

The full protocol, arrays, controls, raw responses derivable from arrays, dose records, summary and review are stored at:

`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/equal-amount-state-response`

See the [registered design](equal_amount_state_response.md) and [machine-readable acceptance](equal_amount_state_response_assessment.json). The prior studies remain at their original paths. The new [storage policy](data_storage.md) applies to future simulation outputs; no historical data were moved or deleted.

## Next scientific test

Repeat the common ±10% reference-amount pulses in moving tissue on the original GPU backend, using all three histories and both preparations, with matched controls and both qualified timesteps. Existing unperturbed moving continuations can be reused only after verifying identical starting states, clocks and protocol correspondence; freeze that reuse in the next protocol. The frozen selection is outcome-informed engineering/scientific follow-up, not new independent replication.

After that, cross chemical states and physical/neighbor contexts to distinguish concentration-dependent kinetics from context-dependent behavior. Neither equal amount nor a persistent waveform alone isolates cell-intrinsic memory.

No moving job was launched by this stage. The optimized-backend qualification remains stopped at the user's request. README scientific claims, manuscript and results ledger were not changed by this assessment.

## Storage reproduction

Following the data2 drive failure, all 30 trajectories were recomputed on data4 from the intact accepted source data, and independently audited again with BDF. All 24 nested response comparisons remain resolved across three histories; the maximum BDF errors match the original audit. Original acceptance and design records are preserved in `archive/study-reviews/2026-10-16-equal-amount-storage-reproduction/`. The current machine-readable acceptance identifies the reproduced evidence and its provenance. This does not add independent histories.
