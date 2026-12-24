# Ternary-overlap energy screen on saved junctions

Prospective protocol, before evaluating the saved-state panel. This tests a new
constitutive candidate after the four-phase penalty failed local checks. All
previous source files/results remain pinned and unchanged. No integration,
production adoption or developmental history is part of this test.

## Candidate and derivation

Let u_i be the four phase fractions, nonnegative and summing to one. Define

$$
e_3(u)=\sum_{i<j<k}u_i u_j u_k,\qquad
E_\alpha=E_0+\frac{3\alpha\sigma_*}{\delta}\int e_3(u)\,dV.
$$

Here E_0 is the pinned pairwise discrete energy, delta=0.03 is the interface
length, sigma_* is the arithmetic mean of the six pair tensions (1.4 in this
fixture), and alpha is a dimensionless nonnegative trial strength. This is
an isolated candidate, not a calibrated embryonic material law. There is no
additional quartic penalty in this test. On the four-phase simplex e_3 lies
between zero and 1/16, with the upper bound at equal fractions.

Its exact added force per voxel volume is

$$
\mu_i^{\mathrm{add}}=\frac{3\alpha\sigma_*}{\delta}
\sum_{\substack{j<k\\ j,k\ne i}}u_j u_k.
$$

On a binary interface, the energy and active-phase derivatives are unchanged.
The absent-phase derivatives increase by a positive amount. Thus the exact
binary profile energy and its motion under the unchanged mobility are preserved;
**all force components are not preserved**. Raising the cost of introducing
another phase is the purpose of this correction.

For an unseeded ternary state (a,b,c,0), define e2=ab+ac+bc and e3=abc. Under
proportional insertion v=((1-r)a,(1-r)b,(1-r)c,r), r=eta*q,

$$
e_3(v)=(1-r)^3abc+r(1-r)^2(ab+ac+bc),
$$

so the added local insertion derivative is

$$
S_{\mathrm{add}}=\frac{3\alpha\sigma_*}{\delta}(e2-3e3).
$$

Near a pure vertex a=1-O(epsilon), b,c=O(epsilon), e2-3e3 is O(epsilon),
whereas the preceding quartic candidate supplies abc=O(epsilon squared).
This derives the proposed improvement in dilute regions; it does not prove
that the total discrete force is stable.

The term also changes the energy and active motion of ternary junctions. Saved
states are therefore not equilibria of this new energy. Finite-width junction
shape and angles must be requalified after relaxation, even though binary
profile energies are identical. A positive three-phase overlap cost is not a
biological prohibition on triple cell junctions.

## Panel, numerical checks and fixed limits

Use the same twelve unseeded saved states (four mesh/clock paths at t=5,5.5,6),
two Gaussian locations per state, and four seeded endpoints. Retain previous
worst-point counterexamples by scanning **all** evolving voxels, without a
fraction threshold or boundary-strip exclusion. Trial strengths are fixed at
[0,0.03,0.1,0.3,1,3,10]; do not extend them after the result.

Keep insertion amplitudes [1e-6,1e-5,1e-4,1e-3] and single-voxel amplitudes
[1e-5,1e-4]. Check each force derivative against a second-order one-sided
energy difference, with the previous tolerance 1e-6 + 1e-4*abs(slope) at 1e-5.
Check added energies against the independent polynomial above at every amplitude
(tolerance 1e-12*max(1,abs(total baseline energy))). Include all per-amplitude
energy changes and actual integrated extra-phase rates. No clipping, hidden
renormalization, mobility modification or phase-specific treatment is permitted.

All six planar pairs at two spacings must retain exact energy, active force
components and velocity. Report increased absent-phase forces explicitly.
For the two earlier 0/2 planar insertion probes, require verified derivatives,
positive insertion slopes/finite energy changes and nonpositive integrated
extra-phase rates at every amplitude, as below. They are analytic reference
profiles, not relaxed discrete equilibria.

Unit checks: unconstrained and simplex-constrained force derivatives, all 24
label permutations, binary preservation, changed ternary motion, analytic
insertion polynomial, dilute-tail scaling, mobility conservation/dissipation,
and rejection when any required panel is incomplete or any local gate fails.

## Candidate selection, with no stability claim

The broad gate remains: all 24 probes must have verified derivatives and
polynomials, slope >1e-8, positive energy changes >1e-12 at 1e-5 and 1e-4,
nonpositive predicted infinitesimal integrated growth and nonpositive actual
integrated growth at all four amplitudes. All four proportional removals from
seeded endpoints must lower energy by >1e-12. All twelve binary fixtures and
both planar insertion controls must pass their stated checks.

The local energy gate remains: in each of twelve states, minimum proportional
insertion slope density S=mu3-sum_i u_i*mu_i must be >=-1e-8 over the entire
evolving disk. Independently verify the worst-point energy derivative and
polynomial; unresolved negative directions block selection. Retain finite
one-voxel energy changes, including sign reversals between amplitudes.

Additionally require the **maximum local infinitesimal extra-phase growth
coefficient** to be <=1e-8 in every state, using

$$
L(x)=\sum_{i=0}^2\frac{u_i}{1-u_i}(\mu_i-\mu_3).
$$

This new, prospectively specified gate prevents integrated decay from concealing
local seeded growth; it is reported separately from the earlier energy gate.
These fields contain no exact pure vertices; fail explicitly if the expression
is singular. This limit concerns a small extra-phase perturbation with the
other fractions varied proportionally. It is not a full spectrum of the evolving
system and cannot substitute for a moving perturbation test.

Select the smallest tested alpha clearing every gate, if any. A selection only
makes it eligible for a separately registered moving-junction relaxation and
mesh/clock plus width/boundary tests. Report the change in active motion on the
saved states, since the candidate no longer preserves ternary forces. If none
passes, record the failure and stop without another automatic coefficient sweep.

## Reproducibility

Isolated source: `embryo/junction_ternary.py`; runner:
`archive/study-runs/2026-11-08-junction-ternary/run.py`.
Pin this protocol, new source/tests, prior source manifests and all inputs before
analysis. Save to data4 at
`output/studies/junction-ternary-20261108`. Require an exact fresh read-only
report reproduction. Prior physical failures are not retroactively changed.
