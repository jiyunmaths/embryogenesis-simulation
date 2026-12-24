# Two feedback interventions produce different failures of opposing-profile formation

## Completed and qualified

The [registered comparison](formation_feedback_control_protocol.json) completes
in **251.12 seconds** on four single-thread CPU workers. All **53 producer
numerical gates, 319 independent reconstruction checks and 54 independent
numerical checks** pass after **47 combined preflight tests**. Both timesteps
agree on every cell band, opposing-pattern flag, retained-preparation flag and
paired effect decision. The intact coarse arm replays the parent fine arm
bitwise. No seed, coefficient, noise amplitude, duration or threshold was
changed after outcomes. [Method and intervention definitions](formation_feedback_control.md).

The result supports complementary roles for state-dependent ligand production
and intracellular self-activation in this circuit and fluctuation regime.
Replacing either term removes the observed opposing N/G pattern, but the
resulting profiles differ: constant secretion favors N-dominant cells, whereas
constant self-activation leaves coexpression. This is a controlled result about
these equation interventions, not universal biological necessity or a genetic
knockout prediction.

## Same progenitor, paired fluctuations, explicit interventions

All **24 reused random preparations** start from the same coexpressing
progenitor with the same finite shared ligand pool. None starts in either
strict N/G band. The original Omega100 fluctuations act on G/N/R through 100,
followed by a noise-free chase through 200. Ten-unit marker means end at
100, 150 and 200. No cell identities are supplied.

The three arms keep the original baseline coefficients and match production
exactly at the starting state:

- **Intact:** unchanged intracellular rates and N-dependent secretion q(N).
- **Constant secretion:** replace q(N) by q(N*) in both the ligand equation and
  production budget. Ligand still obeys its differential equation. Here its
  initial value is exactly the new source/turnover equilibrium, so it naturally
  stays constant; it is not an evolving environmental-feedback control.
- **Constant self-activation:** replace only the direct G and N Hill
  self-activation terms by their progenitor values, before unchanged mutual
  inhibition. Receptor/ERK regulation, cross-inhibition and q(N) remain active.

Away from the progenitor, both interventions change production functions and
therefore deterministic drift and production-plus-loss noise amplitudes.
They do not isolate network architecture while holding all subsequent kinetics
or stochastic forcing amplitudes identical. All arms share the same underlying
Gaussian draws; conditional Brownian bridges pair the two timesteps.

## Formation and partial resolution

An opposing pattern requires at least two strict N and two strict G cells.
Retention requires this at **all three** observations. It does not require
complete N/G resolution or imply biological lineage identity.

| Arm | Opposing preparations at 100 / 150 / 200 | Retained, all 24 | Final nested cells: N / G / coexpressing / Other |
|---|---:|---:|---:|
| Intact |17 / 20 / 20|17/24|147 / 89 / 148 / 0|
| Constant secretion |0 / 0 / 0|0/24|358 / 0 / 26 / 0|
| Constant self-activation |0 / 0 / 0|0/24|0 / 0 / 384 / 0|

These counts are identical at h=0.000625 and 2h=0.00125. The three intact
preparations that acquire opposing bands after 100 do not count as retained
through all marks. Every intact preparation still contains coexpressing cells
at 200; none is completely resolved into opposing N/G bands. Constant secretion
retains coexpressing cells in 16/24 preparations. Its loss of G profiles is not
complete homogenization. The self-activation intervention is coexpressing in
all 24 preparations at every mark and approaches within-preparation uniformity.

For each intervention, the paired intact-minus-control retained fraction is
**0.70833 ± 0.09478 standard error**. Both exceed the registered absolute
0.25 effect floor and two paired standard errors, at both steps. These are
24 paired preparation-level observations, not 384 independent cells, 144
independent histories or new embryo histories.

![Formation profiles under the three interventions](images/formation-feedback-control-profiles.png)

The fine-step final normalized mean (g,n) is **(0.4242, 0.6547)** intact,
**(0.03079, 0.9813)** with constant secretion, and **(0.4361, 0.8086)** with
constant self-activation. Mean within-preparation G/N standard deviations are
approximately **(0.3484, 0.3391)**, **(0.08517, 0.03629)** and
**(1.43e−10, 1.29e−10)**, respectively. Thus the differences involve continuous
profiles and dispersion, not only the strict-band thresholds.

![Retention contrasts and continuous dispersion](images/formation-feedback-control-effects.png)

## Mechanistic interpretation and its limits

In the intact equations, N-dependent secretion lets a cell's chemical state
change the shared signal received by the population. Removing that dependence
produces an overwhelmingly N-dominant outcome under the same starting conditions
and paired fluctuations. Intracellular reinforcement alone does not reproduce
the intact opposing-profile allocation here. Removing the direct G/N
self-activation terms instead permits fluctuations during exposure but no
resolved N/G groups at the registered observations; dispersion nearly disappears
during the chase. This distinguishes the two interventions' outcomes rather
than treating every absence of an opposing pattern as the same failure.

A **post-outcome descriptive linearization**, using the existing analytic
Jacobian without new roots or integrations, finds the common homogeneous
progenitor linearly stable in all three arms (maximum real eigenvalue about
−0.0825). This is consistent with finite-fluctuation basin selection rather
than onset from an unstable homogeneous state. It does not map global basins,
prove uniqueness of the controls' attractors or exclude formation under another
unexamined perturbation. Final maximum normalized intracellular rates are
5.16e−6, 8.19e−6 and 3.25e−9 across both steps, respectively: small residuals,
not a new asymptotic-stability proof.

Noise remains uncalibrated and projects occasional negative gene updates to
zero. The maximum per-coordinate hit fraction is **0.007670** (limit 0.05),
and normalized correction rate **0.0003845** (limit 0.005). These pass the
declared numerical screen; they do not demonstrate physiological fluctuations
or absence of projection bias. G/N/R production bounds are normalization scales,
not hard concentration ceilings; exceedances are recorded without upper clipping.

## Numerical evidence and audit trail

| Diagnostic | Maximum | Limit |
|---|---:|---:|
| Fine/coarse normalized population mean G/N difference |3.622e−5|0.03|
| Fine/coarse band-fraction / retention-fraction difference |0 / 0|0.03 / 0.125|
| Relative ligand-budget residual |5.751e−14|1e−10|
| Deterministic sampled reference-path error, fine / coarse |6.092e−5 / 1.219e−4|0.002|
| Deterministic marker-window error, fine / coarse |6.573e−8 / 1.296e−7|0.002|
| Cell-band / retained-preparation step mismatches |0 / 0|Reported individually|

Twelve full adaptive BDF/Radau integrations use the first two existing
off-root parent initial profiles at amplitude index two, with no noise.
Separate Euler paths exercise all interventions from those same states.
These numerical-only references are not another formation cohort. The
independent reader reconstructs rates, budgets, bridge streams and saved
updates, continuous windows, parent replay, every classification/contrast and
all numerical gates without importing producer analysis. Unsaved all-step
extrema and total projection counts remain producer records.

A read-only repeat passes. Changing one reported intact retained count from
17 to 18 in a temporary copy is detected; original arrays, result and initial
audit remain unchanged. Figures, assessment scripts and final manifests are
archived separately from immutable scientific artifacts.

## Decision

Close this feedback matrix. Together with the
[effective global-cue challenge](formed_profile_challenge_assessment.md), the
evidence supports **feedback-dependent, context-sensitive regulatory
differentiation with substantial coexpression**, while recovery of the original
allocation after strong global instruction is absent in the recorded window.
It does not establish autonomous identity, irreversible commitment, reliable
inheritance, division during formation or differentiation from a fresh zygote.

The next concrete design is the
[conservative profile-partition pilot draft](profile_partition_pilot_draft.md):
test whether mature profiles tolerate a declared 16→32 capacity/amount partition
against undivided and algebraic-copy controls. The draft is **not registered or
launched**. Its question is robustness of transmitted chemistry; copied
concentrations cannot prove identity memory. Formation during growth needs a
separate capacity-aware noise/division law after this numerical preparation.
No stronger noise, new source sweep or longer cue chase is added here.

Output:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/formation-feedback-control-v1`.

- Result SHA-256: `d0479ebf663a571781126b0eaf33913df17bb505f97f48ad80785236b0d217b7`.
- Audit SHA-256: `bbfd08549ac3b9c533dda0d4de70fd7cf3d3d230f81bd350211966c7648ef967`.
- Receipts: `verification.json`, `manifest.json`, `launch.json`, `assessment_metrics.json`.
