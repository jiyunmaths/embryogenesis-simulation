# Decision test: developmental chemical state versus recipient environment

Registered before execution, 23 October 2026. Question: does the larger short-window difference between selected developmental states at t=78 follow their starting chemistry, the recipient environment, or their interaction? This is the next inexpensive mechanistic screen after the accepted timing study, not another onset-time grid.

Cross target chemical-state age (18, 78) with environment age (18, 78) in the same histories 1101–1103 and the same two recipient cell IDs selected at t=78. Environment supplies the fixed volumes/contact transport operator and all initial non-target chemistry. Copy the selected low- or high-ranked donor cell's actual chemical pair from the state age into the recipient. Labels retain t=78 ranks even if reversed earlier. Neighbors' chemicals evolve as finite compartments; geometry stays frozen. Environmental age bundles geometry, volume, transport and initial neighbor chemistry, and does not isolate their individual effects.

Use the same per-history absolute activator doses as the accepted t18/t78/t258 timing comparison, control/negative/positive arms, 24-unit horizon and 0.15 observations. Require each dose <=10% of the minimum target amount in all crossed preparations. Account for target-state transfer amounts separately from the pulse; this is an externally supplied concentration-copy intervention, not conservative swapping. No claim of autonomous memory follows from an immediate nonlinear response.

There are 3 histories × 2 recipient positions × 2 environment ages × 2 state ages × 2 donor states × 3 challenge arms =144 trajectories. Reuse the **72 stored same-age frozen trajectories** from the accepted timing study; compute only the **72 missing cross-age trajectories**. Reused initial conditions and paths are pinned to their accepted hashes. Integrate new paths with DOP853 and independently check every reused/new path with Radau. An independent BDF review then reconstructs all 144 paths and contrasts. This needs no new 3D or GPU simulation. Small scalar/chemical arrays suffice; no phase-field checkpoint copies are made.

Primary measurements use elapsed0–6; elapsed0–24 is secondary. Define W(environment age, state age, donor state) as the target chemical-amount pulse-minus-own-control waveform divided by absolute dose. Define E(environment age, state age) = W(high donor) − W(low donor), preserving signed waveforms for both chemical species. For each history, recipient and pulse sign, report all four E and three age contrasts:

- State-age effect on E at each fixed environment age (two contrasts).
- Environment-age effect on E at each fixed state age (two contrasts).
- Interaction: E(78,78) − E(78,18) − E(18,78) + E(18,18).

Thus there are nine waveform comparisons per history/position/sign/window, 216 nested records, not 216 independent replicas. Each is resolved when its time-weighted two-species RMS exceeds max(0.01, five times the RMS DOP853–Radau discrepancy), with agreeing solver classifications. Require full-path chemical log error and normalized waveform solver error <=1e-5; BDF must meet the same bounds and reproduce the classifications using the registered thresholds. Unresolved does not prove absence or equivalence. No threshold changes after observing outcomes.

Decision rules are per history/position/sign; do not assign one mechanism by majority vote:

1. If E(18,78) resolves, late native states support distinct short-window responses even in the early frozen environment; a late environment is not required in this intervention.
2. If E(78,18) resolves when E(18,18) does not, the late environment enables a resolved distinction between the early selected states during the assay.
3. Age contrasts/interaction quantify modulation; these are waveform differences, not ratios of scalar RMS values or percentages of causal mediation.
4. Only if a clear result changes the scientific claim will a small matched moving-geometry confirmation be proposed. If all differences are explained by the expected state-dependent nonlinear response, prioritize an independent-history confirmation over a larger timing grid. No automatic moving job or parameter sweep follows this screen.

A positive immediate state effect is expected in a nonlinear reaction system and is not independent proof of identity. The assay can separate imposed target starting state from the bundled environment within the frozen model; it cannot establish biological function, commitment, exact onset, polarity-specific causality or an age trajectory between sampled points. The same-age frozen arms may differ from the accepted moving results; report this explicitly. Replication unit remains history, with retrospective selection of extremes.

Output: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/crossed-age-response`. CPU chemistry only, expected minutes rather than a full 3D study; measured runtime and storage will be reported. Existing kernels, qualified protocols and historical ledger remain unchanged.
