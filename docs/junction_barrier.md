# Four-phase junction barrier: prospective saved-state screen

This is a bounded constitutive diagnostic, registered before its saved-field
panel is evaluated. It changes neither the pinned previous reference nor the
production solver. No new dynamics or developmental histories are included.

## Candidate and reason for its form

Let u_i be nonnegative phase fractions with sum_i u_i=1. For exactly four
phases, test

$$
E_\lambda[u]=E_0[u]+\frac{3\lambda\sigma_*}{\delta}
\int u_0u_1u_2u_3\,dV,
\qquad \sigma_* = \frac{1}{6}\sum_{i<j}\sigma_{ij}.
$$

Here E_0 is the existing discrete pairwise energy, delta=0.03 is the interface
length, sigma_ij are its fixed pair tensions, and lambda is a dimensionless,
nonnegative diagnostic coefficient. Sigma_* sets the same tension/length scale
as the original local potential; it is not a fitted biological parameter. The
product is symmetric under relabeling, nonnegative, bounded by 1/256 on the
simplex, and zero when any one phase is absent. The term penalizes simultaneous
four-phase overlap. This is a candidate for the present four-phase benchmark,
not a general rule that four cells should never meet in a three-dimensional
embryo.

The exact added force (energy derivative per voxel volume) is

$$
\mu_i^{\rm add}=\frac{3\lambda\sigma_*}{\delta}\prod_{j\ne i}u_j.
$$

For u_3=0 it leaves the energy and all three active-phase forces unchanged, but
raises the absent-phase force wherever all three other phases coexist. On an
exact two-phase field all four added forces vanish. Thus exact binary tensions
and the unseeded three-phase motion are unchanged under the original mobility.
The change to the force comes from differentiating the added energy; no clamp,
renormalization, special phase label or mobility modification is allowed.

Along the earlier insertion u_i(eta)=(1-eta*q)u_i for i<3, u_3(eta)=eta*q,
its energy change is also available independently as the polynomial

$$
E_{\rm add}(\eta)=\frac{3\lambda\sigma_*}{\delta}
\sum_x \eta q(x)[1-\eta q(x)]^3 u_0(x)u_1(x)u_2(x)\,\Delta V.
$$

## Fixed panel and controls

Use the previous moving-junction fields and verify their pins and hashes.
Use all 12 unseeded states (four mesh/clock paths, times 5, 5.5, 6), both
previous Gaussian profiles, and all four seeded endpoints. Test lambda
[0, 0.1, 0.3, 1, 3, 10, 30] in full, without extending the range after results.
Insertion amplitudes remain [1e-6, 1e-5, 1e-4, 1e-3].

Preserve the earlier derivative tolerance (1e-6 absolute plus 1e-4 relative at
eta=1e-5). Verify the new energy against the independent polynomial and verify
its analytic derivative with finite differences. Keep all per-amplitude energy
and integrated mobility responses, including any disagreement in sign.

Controls comprise all six planar phase pairs at dx=0.02/0.01, exact baseline
energy/force identity at every tested coefficient, and the previous planar
0/2 insertion profiles (one additional phase). Those three-phase profiles also
have zero added energy, although their absent fourth-phase force may change.
Check all 24 label permutations of a manufactured mixed state, the unconstrained
energy derivative on mixed fields, tangent derivatives on simplex fields, the
mobility dissipation identity, and the unchanged active rate on a ternary field.

## Broad-probe gate and local falsification

A coefficient passes the broad-probe screen only if all 24 insertion cases:

- pass the derivative and independent-polynomial checks;
- have slope >1e-8 and positive energy changes >1e-12 at eta=1e-5 and 1e-4;
- have predicted infinitesimal integrated extra-phase rate <=0;
- have actual integrated extra-phase rate <=0 at all four amplitudes.

It must also make proportional removal lower the energy by more than 1e-12 at
all four seeded endpoints, and preserve all exact binary controls. Report every
coefficient. The smallest coefficient satisfying these conditions may be named
as a **broad-probe candidate**, not a qualified material or stability result.

To avoid hiding localized instability in spatial averages, measure on every
unseeded interior grid point

$$
S(x)=\mu_3-\sum_{i=0}^2u_i\mu_i.
$$

S is the derivative for inserting phase 3 locally while reducing the other
fractions proportionally. Report its minimum, count below -1e-8 and integrated
negative part over the entire unfixed disk. Also report the pointwise
infinitesimal mobility growth coefficient; positive local growth alone on a
nonstationary field is not an eigenvalue or an energy-direction test.

At each coefficient/state, independently check the most negative S point with
a one-voxel insertion at amplitudes 1e-5 and 1e-4. A resolved localized failure
requires S<-1e-8 and both measured energy changes<-1e-12. This is an explicitly
registered adversarial probe, not a representative sample of tissue. If any
localized probe fails, **do not advance** that coefficient to moving qualification,
even when the broad-probe gate passes. A negative slope density below -1e-8
without a resolved finite energy decrease is unresolved and also blocks advancement.
Report its position and local fractions;
do not silently restrict the test to the junction center.

If no coefficient clears both screens, stop and diagnose the failure. If one
clears them, register a separate moving-junction/mesh/clock/width study before
claiming dynamical stability. Existing angle diagnostics and physical failures
remain intact. A penalty confined to four-phase overlap may not address weak
three-phase tails; this is a tested limitation, not grounds to change gates.

## Reproducibility

Run new code in `embryo/junction_barrier.py`, with an isolated runner under
`archive/study-runs/2026-11-08-junction-barrier/`. Pin sources, tests, this protocol
and all input manifests before computation. Save outputs under
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/junction-barrier-20261108`.
Rerun the analysis read-only and require exact report equality. Do not modify
any previous study's pinned files. No simulation/production adoption is authorized
by this screen's success alone.
