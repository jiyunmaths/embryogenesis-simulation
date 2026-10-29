# Full withdrawal with moving geometry: 72-unit experiment

## Question and design

Do the low/high chemical preparations remain distinguishable after complete contact withdrawal when all cells' chemistry, geometry and polarity co-evolve? Compare the same preparations with frozen geometry to measure the effect of continued mechanics. This is a mature-tissue intervention, not uninterrupted formation from a zygote or a test of biological identity.

Use the same three independent histories (1101–1103), selected target IDs (23, 15, 15), polarity-only mechanical context, and intact / abrupt 1% / ten-unit linear ramp to 1% schedules. Each low/high preparation is run at dt=0.001875 and 0.0009375: 36 moving trajectories and matching frozen controls, nested within three histories. Both clocks start from the **identical accepted fine prepared checkpoint**, retaining all phase and chemical corrections, rather than comparing differently inherited source-clock endpoints. Only clock fields and the declared horizon change. Each path is rerun from elapsed zero for a complete standalone record; earlier short runs remain untouched.

**Timing choice:** all paths run 72 units, physical t258–330. This replaces the earlier proposed unequal 60/70-unit horizons with a common physical-time window, giving abrupt and intact schedules 72 units and the completed ten-unit ramp 62 units of follow-up. The primary comparison uses the shared final 24-unit window (elapsed 48–72). Do not present this as equal time since withdrawal completion. Report full trajectories, and if comparing withdrawal ages use explicitly aligned/interpolated times and label that secondary analysis.

The ramp reaches 1% at exact elapsed 10 in its continuous definition. This time lies between mechanical timesteps. Keep the qualified beginning-of-step schedule evaluation; record the actual bracketing steps and require the first step after 10 to use 1%. The separate frozen ODE is segmented exactly at 10, with each solver carrying its own endpoint state. No mechanics clock is silently rounded, reset, or shortened at the ramp corner.

## Equations and preparation

Reuse the isolated `WithdrawalGpu` adapter and the qualified PyTorch plus custom-CUDA mechanics, geometry and compensated chemistry. Recompute contact conductances and volumes each step; scale both directions of target-incident chemical conductances after the physical contact cutoff, and rebuild the conservative volume-weighted Laplacian. No change to mechanical adhesion, raw contacts, or the separate polarity alignment graph is imposed by permeability withdrawal. Chemistry can affect polarity through the existing equations. The polarity-only branch has zero activity-dependent isotropic tension/adhesion contrast.

Prepared chemistry comes from the frozen settled network and selected local low/high equilibria; this intentionally resets chemistry on a mature geometry. The study does not isolate restart relaxation from uninterrupted development. Reaction activity remains sustained; no finite nutrient budget is modeled.

## Gates fixed before execution

1. Acceptance hashes and all registered source/input pins must match before and after execution. Use the qualified GPU UUID and CUDA binary. Check each actual start for eight steps against independent NumPy mechanics/geometry/chemistry with unchanged prefix tolerances.
2. Exact correction-aware checkpoint replay for eight steps at the start and at elapsed 12 and 36, retaining withdrawal metadata. Preserve physical time, IDs, lineage, target volumes and random state; no division is allowed.
3. Every-step physical checks: volume error <5%, radius >=4 voxels, no clipping, dilution error <=2e-14, finite positive chemistry. Record physical extrema. At every 0.15-unit observation require connected cells, boundary occupancy <1%, and transport row-sum and weighted-conservation errors <=1e-10. Save spectra and complete chemistry, geometry and transport observations (481 per path).
4. Fine/refined comparisons use the **full sampled trajectory**, not only endpoints: chemical log error <=0.005, polarity <=0.01, relative volume <=0.005, relative transport <=0.01; no unmatched times or cells. The chemical limit retains the tighter refinement tolerance. These are new full-window checks; short qualification alone does not qualify the longer experiment.
5. Frozen DOP853 and Radau paths start from the exact same prepared chemistry and initial measured transport, with the identical withdrawal schedule. Require maximum log disagreement <=1e-5. Segment both solvers at the ramp endpoint.
6. Stop on any failed numerical gate or timestep-dependent primary outcome; preserve the failure state. No tolerance widening, silent reruns, or automatic extra histories. Independent saved-data review follows completion. This protocol does not require an outcome to be resolved to count the numerical run as complete.

## Primary finite-window outcomes

For low/high preparations in the same context, define target separation as RMS of the log activator ratio and log inhibitor ratio. Use all 161 observations in the final 24-unit window:

* **Sustained late separation:** the minimum target separation exceeds 0.1.
* **Late target convergence:** the maximum target separation is at most 0.001.
* **Unresolved:** neither condition holds, including late switching or intermediate separation.

Compute these separately for moving and frozen paths at both clocks. Require classifications to agree across clocks for each geometry arm. These categories measure finite-window behavior; no stationary Jacobian criterion is imposed and they do not establish equilibrium stability. Target convergence does not imply a spatially uniform network. Report population contrast and other-cell changes alongside target trajectories during review. Low/high are preparation labels, not inferred cell identities.

## Execution and storage

One serial GPU coordinator prevents competing jobs on the qualified device. Plan roughly 24–32 hours initially, to be revised from completed fine/refined pairs; checkpoint I/O and actual-start checks contribute to runtime. Four full checkpoints per path (prepared, two restarts, final) are expected to consume about 35 GB on the data drive, plus histories and controls. The study does not alter prior outputs, README scientific claims, manuscript or results ledger. Completion remains pending review until separately assessed.
