# Persistent-state response in moving tissue

Registered 16 October 2026. The user stopped optimized-backend qualification; this scientific assay uses the original `WithdrawalGpu` mechanics and chemistry implementation, not `OptimizedWithdrawalGpu`.

## Question and design

Do retained low/high preparations show reproducibly different responses to the same fractional perturbation while geometry and chemistry continue evolving? Use intact-coupling physical t330 endpoints from the accepted long withdrawal study in histories 1101–1103. Use the refined endpoint for both new clocks, so each comparison starts from identical inherited arrays. Low/high are preparation labels, not cell types; their physical states may have diverged. This is a joint state-and-context behavioral assay, not isolation of a cell-intrinsic effect.

For each history and preparation, run an unperturbed control and separate 0.9/1.1 target-activator pulses. Inhibitor and other cells are unchanged at intervention. These are external withdrawals/additions, not amount-conserving exchanges. Scale represented concentrations with their chemical correction; record signed amounts. Equal fractional pulses do not imply equal absolute doses. Match each perturbed path against its own unperturbed continuation.

Three histories × two preparations × three pulse/control conditions × two clocks = 36 moving paths, with matching frozen chemical references. Run physical t330–354 (24 units), sample every 0.15. Primary response window 0–6; secondary 0–24. This measures early response and residual deviation, not indefinite recovery. No claim of equilibrium stability is required for drifting controls. Units of replication remain three histories.

## Analysis fixed before execution

Target response waveform for each species is log(pulsed/control) divided by |log(pulse factor)|. Compare low/high preparation waveforms using time-weighted RMS distance over the two species. Report signed waveforms, species-specific peak absolute gain, absolute-log response area, residual deviation at 24, and effects on the other cells. Do not infer identity from baseline separation or activity-derived mechanical coefficients alone.

Require complete positive matched paths. For each pulse/history, compute waveforms at both clocks and require maximum normalized waveform discrepancy <=0.01. Report the RMS response separation with its measured timestep uncertainty. A descriptively resolved difference requires separation > max(0.01, five times the sum of low/high waveform RMS timestep discrepancies), at both clocks. This is a registered numerical resolution rule, not a p-value or proof of biological identity. Evaluate primary and secondary windows separately. Frozen references show whether continued geometry changes response differences; their correspondence is also checked across clocks.

## Numerical gates and provenance

Use original GPU kernels and solver step; only the already-tested checkpoint-backend rejection guard differs from the historical source. Preserve original source snapshot and pin the current source explicitly. No optimized imports or default changes. Retain phase carry, chemical correction, all per-step physical/positivity gates, boundary/connectivity/conservation checks at observations, eight-step CPU actual-start checks and exact restarts at start and elapsed 6/12. Use dt=0.001875/0.0009375 and full-path gates: chemical log <=0.005, polarity <=0.01, relative volume <=0.005, relative transport <=0.01, no unmatched observations. Additional waveform checks above prevent normalization from concealing timestep error. Frozen DOP853/Radau disagreement <=1e-5. Stop on failure; no automatic tolerance widening.

Reuse the reviewed long-path runner in an isolated namespace, changing only start preparation, horizon (24), and expected observation count (161). Original solver/global modules remain unchanged. Independent saved-data review follows completion; no scientific acceptance from job completion alone.

## Resources and interpretation

One serial original-GPU coordinator; initial estimate 10–14 hours including checkpoint/CPU overhead, to be updated from measured speed. Four checkpoints per path may use 35–40 GB on the data drive; check free space before launch. The stopped optimization outputs are preserved. This assay tests finite-window response differences in three existing mature contexts, not fresh developmental emergence, autonomy, inheritance, polarity-specific causation or equal-amount response equivalence. Those remain separate experiments.
