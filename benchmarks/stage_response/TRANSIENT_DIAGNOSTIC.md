# Saved-trajectory diagnostic of the fraction/rank conflict

Analyze only the completed, reviewed `transient-feasibility-v1-completion`
outputs. Pin inputs and this protocol before execution. No new integrations,
parameter sweep, altered kinetics, measurement noise or late-stage data. This
is an exploratory diagnostic using early outcomes already used for calibration;
per-litter choices below are oracle explanations, not cross-validation.

## Shared-clock versus within-litter conflict

Recompute each litter's initial/arm/effect fraction constraints (0.10) and both
qualified rank constraints (0.20) on all nine full-fit mapping grids. Retain the
all-embryo qualification rule. For each litter report feasible counts and its
minimum joint discrepancy, with a deterministic first-index tie break. Compare:

1. Shared mapping, reception and clock across all four litters (original test).
2. Shared mapping and reception, but each litter may choose its own clock.
3. Shared mapping, but each litter may choose its own reception and clock.
4. Each litter may choose its own mapping, reception and clock.

If level 2 succeeds, a shared clock suffices to explain sampled joint failure.
If it fails but level 3 succeeds, removing only the shared clock is insufficient.
If any litter fails even level 4, a within-litter conflict remains under every
sampled choice. These are nested existence tests on saved arrays, not new fits
with predictive standing. Also report per-litter fraction-only and rank-only
feasibility to distinguish absence of either from lack of intersection.

## Relaxation and ordering

Use all five selected fits' saved 13-time-point LSODA/Radau/BDF trajectories,
including all nine starting embryos and two arms. No interpolation or invented
event times. For each sample compute q_i=r F/(1+N_i²), delta_i=G_i-q_i,
max(abs(delta))/alpha, RMS(delta)/alpha, and RMS(delta)/range(G) when nonzero.
The last measure avoids calling a residual small just because alpha is large.
The dynamics imply dG_i/dt=-delta_i/tau_G. Since q changes, delta is not simply
an exponentially decaying initial mismatch:

delta(t)=exp(-t/tau_G) delta(0) - integral_0^t exp(-(t-s)/tau_G) q'(s) ds.

Report t/tau_G and the homogeneous initial-memory multiplier exp(-t/tau_G).
These describe the model's imposed clock, not physical relaxation measurements.
Compute q' from the original equations for an algebraic consistency check and
report the frozen-target identity separately from any moving-target claim.

Evaluate raw and near-tie collapsed ranks at each sample. Use prior size,
range, near-tie and three-solver spread gates. Use rho<=-0.95 only as a declared
descriptive threshold for nearly inverse ordering, not an experimental pass
criterion. Recompute EPI fractions and aggregate equally by embryo within litter.
For each litter report the first sampled interval with both arm fractions and
treatment effect within 0.10, the first interval with both qualified rank errors
within 0.20, and their sampled intersection. Also list qualification failures;
do not interpolate between samples or infer unsampled nonintersection.

Replace G by q algebraically at the same saved N,F and report rank and fraction
changes. This is a readout sensitivity calculation, not an integrated fast-G
limit or a causal intervention. q decreases strictly with positive N at common
rF, but finite numerical ranges/ties can still prevent rank qualification.

Primary interpretation uses the full-fit trajectories. Omitted-fit trajectories
are sensitivity checks, not independent biological replicates. State/fraction
and rank verification must be distinguished. Reconstruct source endpoint
fractions/rhos and require residual max-norm disagreement between solvers
<=1e-7 after scaling by alpha. Save all diagnostics, verify pins, and perform an
independent formula/feasibility review before updating the scientific summary.

## Decision and stopping rule

Conclude whether a shared clock alone can resolve the sampled feasibility
conflict, and whether rigid ordering coincides with approach to q in the selected
windows. A temporal association or algebraic substitution cannot establish that
tau_G causes the experimental mismatch. If needed, propose one separately
registered, controlled kinetic intervention; do not run it automatically.
Measurement mapping, absence of observational noise and shared-ligand structure
remain alternative explanations. No late-data evaluation follows this diagnostic.
