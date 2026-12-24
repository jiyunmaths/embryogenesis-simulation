# Coupled-population stability and imposed-source ramp: assessment

The fixed 16-cell shared-pool and ring tests support a **locally stable
coexpressing state** under the conditions examined. Tiny prescribed receptor
differences decayed in every tested case, both with the zero-source control
and with the external ligand-source ramp. This is a result about one fixed
chemical circuit and starting state, not a conclusion that noise-driven
formation or biological identity is impossible.

The full-ligand model, source, perturbations, fixed kinetics and acceptance
limits are specified in the [original protocol](identity_mode_ramp_protocol.json)
and [methods](identity_mode_ramp.md). The [formation reconciliation](identity_formation_reconciliation_2026-11-15.md)
explains why this deterministic setup should not be compared directly with
the earlier noisy or dividing experiments.

## What was tested and observed

- We followed one coexpressing equilibrium branch by fixing ligand for the
  root calculation, then deriving the external source needed to maintain it.
  Population eigenvalues include dynamic production and loss of ligand. The
  branch produced 35 points over F = 0.05755–0.06605; root solving stopped
  in both directions, so this is **not an exhaustive bifurcation diagram**.
  Four points require a negative source (an imposed sink). Only eight points
  have a source in the tested ramp's nonnegative 0–0.0015 range; their largest
  real eigenvalues are −0.09036 for the uniform mode, −0.08948 for shared
  transverse modes, and −0.09036 across the sampled ring transverse modes
  and conductances. These numbers describe the sampled roots only.
- Both contexts were tested with six initial profiles, two source arms and two
  solvers: 48 nonlinear paths, plus 40 finite-time mode propagators. No path
  met the registered sustained anticorrelated G/N-contrast rule during the
  sampled interval 380–400. This rule is weaker than the fresh study's strict
  G- and N-dominant cell-band criterion and is not a biological fate marker.
  Exact-uniform initial conditions stayed uniform. The largest peak normalized
  G and N ranges across the specified small spatial seeds were about
  3.85e-5 and 3.17e-5; terminal ranges were at numerical roundoff.
- Instantaneous eigenvalues along the baseline and ramp reference remained
  negative for the modes sampled; their largest real parts were −0.08948 and
  −0.08873, respectively. Some normalized full-state perturbation directions
  exhibit transient amplification: the maximum sampled propagator singular
  gain was approximately 2.02. This gain is norm- and direction-dependent,
  and does not imply the particular receptor seeds, strict fate profiles or
  a lasting pattern doubled.

The source is an imposed, spatially uniform addition, not clamped ligand or
a measured embryonic FGF4 history. Its variation can move the common chemical
state; it did not create sustained contrast from the specific tiny seeds
tested. Larger perturbations, continuous stochastic noise, alternate kinetic
parameters, growing graphs and other branches are not ruled out by this test.
It does not establish spontaneous autonomous cell identity.

## Numerical status and provenance

The initial full run completed all paths but **failed its predeclared ligand
budget gate**: 2.8814e-9 versus a 1e-9 relative limit. The independent audit
located this maximum at early BDF startup in the shared, ramped uniform path;
the ring counterpart also failed. A BDF invalid-subtract runtime warning was
emitted in the original run; its precise cause remains unexplained. The saved
states were finite. The original failure remains part of the record.

After observing the failure, an independent two-path diagnostic found the
residual decreased with tighter tolerances. A separate full repeat, with
[registered refinement](identity_mode_ramp_refinement_protocol.json), kept
the scientific design and acceptance thresholds fixed and tightened relative
and absolute solver tolerances tenfold to 1e-10 and 1e-12. This is a
post-result numerical qualification, not a blinded scientific replication.
All 48 paths and 40 modes completed in 60 seconds and passed all eight
producer checks. The largest relative budget residual was 2.9174e-10; the
maximum normalized BDF–Radau trajectory difference was 1.10e-9 and maximum
relative mode-gain difference 1.08e-9. Uniform spread was 5.56e-16. The
refined log recorded no runtime warning.

An independent [saved-array audit](../archive/study-launches/2026-11-15-identity-mode-ramp-independent/audit-refinement.json)
passed nine checks, reconstructed the budget and branch, independently
compared full and block spectra, and checked projected nonlinear perturbations
against mode propagation. The worst normalized projection difference was
4.74e-10. Its [original/refined comparison](../archive/study-launches/2026-11-15-identity-mode-ramp-independent/comparison.json)
found identical classifications in all 48 cases; the maximum normalized cell
difference was 6.01e-9. A direct rerun of both refined shared/ramp/uniform
solvers exactly reproduced their saved paths. These checks do not establish
convergence of untested parameters or other physical models.

Simulation arrays and producer receipts are in
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/identity-mode-ramp-v1`
and `.../identity-mode-ramp-refinement-v1`. Both retain source hashes. The
mechanics and division/transport integration gates remain separate.
