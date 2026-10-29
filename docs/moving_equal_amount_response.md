# Equal-amount responses with moving geometry

Registered before execution. Original `WithdrawalGpu` backend only; optimized qualification remains stopped. Output root: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/moving-equal-amount-response`.

## Design and reuse

Use all three existing histories (1101–1103), low/high intact-coupling t330 preparations. Apply common signed activator amounts ±0.10 m*, where m* is the smaller initial target activator amount from the accepted frozen equal-amount study. Both preparations receive the same signed amount; do not select only the largest response. This is follow-up to the frozen results, not additional independent histories. The 5% dose is not repeated in this moving stage.

Run both dt=0.001875 and 0.0009375, physical t330–354, with 0.15-unit observations. Three histories × two preparations × two signs × two clocks gives 24 new moving paths. Reuse the twelve reviewed original-GPU unperturbed continuations from `moving-state-response`. Pin their prepared checkpoints, histories, chemistry arrays and results against the saved-data review. Restore their exact prepared checkpoint for each clock, preserving all numerical corrections; alter only target activator and its correction with compensated addition of Q/V. Keep every other chemical/physical array and intervention metadata unchanged. Verify source clock, horizon, volumes and target IDs. The accepted parent protocol uses the same inherited refined endpoint for both clocks.

Controls are paired by history, preparation and clock, never pooled. Both start from the same original refined inherited state as the parent assay. Reusing them saves twelve GPU trajectories. A changed source, solver, physical configuration or mismatched clock invalidates reuse. The original solver/kernel pins from the accepted parent must match; adding this new adapter does not require rewriting the parent's historical list of files.

## Response definitions

Primary moving waveform: [V_pulsed(t)c_pulsed(t) − V_control(t)c_control(t)]/|Q|, for both species in the target cell. Unlike a fixed-volume concentration response, this measures actual chemical amount differences, including any volume changes. Frozen waveforms use their fixed initial volumes and match the accepted frozen definition. Save concentration and log responses as secondary measures; do not normalize by different fractional doses. Initial waveform must be signed unit activator and zero inhibitor to within 1e-9.

Primary window 0–6; secondary 0–24. Compute low/high time-weighted two-species RMS waveform separation, peak gains, absolute areas, residuals and neighbor effects. Require maximum normalized moving waveform difference between clocks <=0.01. A resolved response separation exceeds max(0.01, five times the sum of low/high RMS waveform timestep discrepancies) at both clocks. Report continuous values and uncertainty, not only labels. Use the same criterion for frozen controls; check frozen normalized waveform agreement between DOP853/Radau <=1e-5 to resolve the small high-state fractional dose. A frozen solver check in raw log units alone is insufficient after division by a small dose.

## Numerical gates

Same accepted original CUDA binary and methods; original PyTorch/compensated chemistry/phase carry. Eight-step independent CPU prefixes and exact checkpoint replay; further exact replay at elapsed 6/12. Keep every-step positivity, volume, radius, no-clipping and dilution checks. All 161 observations must satisfy IDs/clock correspondence, boundary occupancy, connected cells and conservative transport. Full-path timestep limits remain chemical log <=0.005, polarity <=0.01, relative volume <=0.005, relative transport <=0.01, with no unmatched observations. Initial signed amount error <=1e-10 relative to |Q|; no changes in other represented chemical amounts at intervention. Keep source, dose and evidence hashes.

DOP853/Radau frozen references accompany each path. Reuse the reviewed frozen unperturbed controls from the accepted moving parent; independently recompute their Radau controls when evaluating dose-normalized solver discrepancy. Keep the prepared geometry's initial transport. The stored visible initial concentration defines the frozen ODE; moving chemistry also retains the rounding correction as in previous assays.

Stop on any gate failure; retain evidence and do not widen thresholds. Completion requires a separate saved-data review. All paths use the new data drive; existing controls are read-only on the old drive.

## Scope and runtime

24 new paths, three independent existing histories. About 7–9 hours initially, based on the preceding original-GPU timings, subject to reference/checkpoint overhead. Approximately 24–30 GB new data. No new GPU backend qualification, fresh developmental replication, autonomy or lineage claim. Equal amount removes dose inequality but does not equalize concentrations, volumes, local kinetics or neighbor context. Test context exchange separately before assigning differences to cell-intrinsic identity.
