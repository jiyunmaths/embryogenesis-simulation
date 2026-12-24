# Cross target state with coupled-network background

The [withdrawal result](opposing_input_withdrawal_assessment.md) shows that
reversed profiles persist after natural inputs are restored. Other cells and
ligand pools also retain challenge history. This [fixed protocol](target_background_cross_protocol.json)
asks which parts of that initial condition are sufficient for persistence.

## Factorial initial-condition intervention

Use the native and withdrawn trajectories from the accepted study at their
**first state, time 280**, not their time-370 endpoints. At each solver and
orientation, the two source states share capacities, contact conductances,
ancestry and target sites. Cross two factors:

| Target intracellular donor | Background donor | Role |
|---|---|---|
| Native | Native | Reused native control |
| Switched | Native | New hybrid: switched target state in native surroundings |
| Native | Remodeled | New hybrid: native target state in challenged surroundings |
| Switched | Remodeled | Reused withdrawn control |

Target state means G/N/R/E at both selected sites. Background means **every
other cell's G/N/R/E plus all 32 ligand amounts, including target-associated
pools**, with the background's cumulative production/loss budgets. This is an
operational partition; those effective ligand pools are not resolved
extracellular anatomy. Ligand and budgets come from the same donor, so the
full-history amount balance is preserved without a correction/reset. Capacities,
contact graph and lineage labels match exactly between sources. Changing
regulatory activities is an initial-condition intervention; their totals are
not conserved substances in this model. No cell is physically transplanted or
relabelled, and no target is selected again from its switched profile.

Every branch subsequently follows the same fixed intracellular kinetics and
full natural ligand secretion, degradation and conservative exchange. There
are no receptor-input overrides. Native surroundings remain dynamic and can
respond to the transplanted state; this does not clamp the environment or
isolate a cell.

## Fixed timing, readouts and attribution

Use time 280–370, observations and maximum steps 0.25, late window 350–370.
All four previously qualified solver settings and both rotated preparations
remain. Use each variant's own sources. Dynamic native original-site and
opposite-site profiles are the counterfactual references.

Classify **original profile**, **reversed profile** or **mixed/unresolved**.
Original/reversed requires both G/N directed midpoint margins >0.01 of their
invariant bounds and full G/N/R/E nearness margin >0.01 normalized RMS toward
the corresponding reference at every late observation. These are profile
criteria, not biological lineage labels or exact reference reconstruction.
Also report absolute distances and displacement from the hybrid's own start.

Report four per-target matched contrasts: target-state change at each fixed
background, and background change at each fixed target state. For normalized
four-variable RMS separation report the endpoint, late minimum and late maximum.
A persistently resolved difference requires late minimum >0.01. It can exist
without changing the binary profile classification; do not collapse amplitude
and class effects. Interpret per history/preparation; cells and numerical
controls are nested.

Switched targets retaining reversal in a native background, compared with native
targets remaining native there, would establish target-state sufficiency **for
this finite-window coupled outcome**. Native targets reversing in a remodeled
background would establish background sufficiency under the same restriction.
Failures or mixed outcomes remain informative. Neither sufficiency result
proves isolated-cell memory, necessity of a gene circuit, attractor stability or
biological identity. The remodeled-background factor deliberately combines
neighbor-cell and ligand histories; it cannot separate those two mechanisms.

## Numerical gates and exact reuse

Sixteen new hybrid integrations on two single-thread CPU workers; reuse the
16 complete native/withdrawn control trajectories. New-root symlinks explicitly
point to prior control NPZ files, while new JSON receipts identify their source
keys/hashes and `integration_performed: false`. Preserve all prior files.
Evaluate 32 trajectories; do not report these as 32 new runs.

Manufactured tests enforce the exact partition, unchanged/background-linked
amount budgets, matching source structure, natural input law and crossed-source
selection. Check source hashes, initial composition, non-target and ligand
locality, all-state physical boxes and amount budgets, solver path/log agreement,
rotation, reference separation, unchanged diagonal controls and profile/contrast
readouts. Existing thresholds and log-eligibility floor remain fixed. An
independent saved-array reader reconstructs every gate and observation without
solving. Absence of profile reversal or a resolved context effect is a scientific
outcome, not a numerical failure.

No new prefix, donor, ligand-only split, dose/timing sweep, kinetics, division,
mechanics, fitting or experimental outcome is opened automatically. Preserve
numerical failures. Bound claims to the one engineered post-cleavage graph.

```bash
python -m embryo.target_background_cross --execute --output /new/immutable/root
```
