# Four-phase barrier screen: broad improvement, localized failure

Completed 8 November 2026. **No tested coefficient is eligible for a moving
qualification run.** The candidate reverses the earlier broad energy probes,
but localized negative directions remain. Its implementation is verified;
its physical sufficiency fails the [registered screen](junction_barrier.md).
The original moving-junction failure and production solver are unchanged.

## What was tested

An isolated reference module adds a nonnegative energy cost proportional to
u0*u1*u2*u3. Its derivative raises the cost of introducing an absent fourth
phase where all three others coexist. It leaves exact binary energy/forces,
and exact ternary energy/active motion, unchanged. The coefficient lambda is
an uncalibrated diagnostic parameter, not a measured biological quantity.

The fixed panel comprises seven coefficients, the same 24 broad insertion
probes, twelve unseeded saved states for localized probes, four seeded endpoints
for removal, and all six planar pairs at two spacings. The twelve states are
three saved times in four numerical paths, **not twelve independent histories**.
No new trajectory was integrated and no developmental history was added.

## Broad probes improve, but do not establish stability

| Barrier strength lambda | Broad probes passing all conditions | Seeded removals lowering energy | Localized two-amplitude failures | Most negative local slope density |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 0/24 | 0/4 | 12/12 | -2.4841 |
| 0.1 | 0/24 | 0/4 | 12/12 | -2.2332 |
| 0.3 | 0/24 | 0/4 | 12/12 | -1.8620 |
| 1 | 24/24 | 4/4 | 12/12 | -1.2107 |
| 3 | 24/24 | 4/4 | 12/12 | -0.6060 |
| 10 | 24/24 | 4/4 | 6/12 | -0.2213 |
| 30 | 24/24 | 4/4 | 0/12, unresolved by this finite-amplitude gate | -0.08477 |

Passing a broad probe requires positive insertion-energy derivatives and finite
energy changes, nonpositive infinitesimal integrated growth, and nonpositive
actual integrated growth at all four amplitudes. At lambda=1, all 24 pass;
energy slopes range from +0.01366 to +0.05527. Removing the extra phase lowers
energy by 0.0001272–0.0001289 at the four seeded endpoints. These are meaningful
improvements over the unmodified energy.

However, a Gaussian average can conceal a smaller region in which insertion
is still favorable. The registered local screen searches every evolving grid
point, then independently tests the most negative point in each saved state.
At lambda=1, all twelve local probes lower energy at both amplitudes. For example,
in the finest endpoint, the local fractions are approximately
(0.8304, 0.1220, 0.04766, 0), and one-voxel insertions change energy by
-1.18e-9 and -8.66e-9 at amplitudes 1e-5 and 1e-4.

Increasing the coefficient reduces but does not remove the negative derivatives.
At lambda=30, all twelve selected points still have a negative derivative,
verified by finite differences. Their finite energy changes are negative at
1e-5 and positive at 1e-4; therefore none meets the registered requirement of
a decrease at **both** amplitudes. This is an unresolved finite-amplitude local
screen, not a pass. The protocol explicitly blocks advancement when a negative
local derivative remains, even if both finite-amplitude thresholds are not met.
No coefficient was selected for moving registration.

The local slope density is a directional energy derivative, not a dynamical
eigenvalue. These results do not prove that every possible future trajectory
is unstable or that every four-phase penalty must fail.

## Why this particular correction is insufficient

The added absent-phase force is proportional to u0*u1*u2. It is strongest in
the three-phase core and becomes small when two of those fractions are small.
As lambda increases, the worst point moves into these dilute regions. For the
finest endpoint it moves from (-0.075, -0.145) without the penalty to
(-0.075, -0.405) at lambda=30. The latter has fractions approximately
(0.99059, 0.007291, 0.002122, 0).

A separately labeled [post hoc decomposition](../archive/study-reviews/2026-11-08-junction-barrier/tail_diagnosis.json)
separates the original local-potential, gradient, and added-penalty contributions
at these selected points. At lambda=1 in the finest endpoint, the slope density
is 8.112 - 9.998 + 0.676 = -1.211. At lambda=30 it is
0.9460 - 1.0952 + 0.06436 = -0.08477. The reduction in gradient energy exceeds
the combined local potential and new penalty in these directions.

The strongest-coefficient worst point is only 0.0381 model lengths from the
fixed boundary, so a boundary contribution remains possible. Nevertheless,
excluding a band of width 2*delta=0.06 still leaves a minimum slope density of
-0.04944 in that same finest endpoint. This post hoc check does not alter the
registered whole-disk failure or establish boundary independence. It shows that
simply discarding the boundary-adjacent worst point would not remove every
negative direction.

## Verification and next decision

All **37 focused tests pass**, covering unconstrained and constrained derivatives,
24 label permutations, binary preservation, unchanged ternary motion, the exact
insertion polynomial, mobility dissipation/conservation, and rejection of broad
success when the local screen fails. All 84 binary fixtures preserve energy and
all force components exactly. All 252 broad/local derivative checks pass. The
zero-coefficient broad slopes reproduce the earlier report to 5.21e-18.

The screen completed in 8.35 seconds. A fresh read-only rerun reproduced the
entire report exactly in 8.42 seconds; all **47 source/input pins** and saved
artifact hashes verify. No failure files are present. The
[review archive](../archive/study-reviews/2026-11-08-junction-barrier/)
contains reports, protocol, tests, hashes and verification. Full outputs are at
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/junction-barrier-20261108`.

**Next priority:** derive a correction or interface representation that controls
the energy direction in dilute interface regions while retaining the prescribed
binary tensions. Start with the potential/gradient balance and absent-phase
conditions; do not simply increase this coefficient or hide the issue through
mobility/clipping. Keep the present fields as regression counterexamples. Any
new candidate must clear the broad and local screens, then undergo a separately
registered moving, mesh/timestep and width/boundary qualification. This screen
does not justify a new long run, packing or developmental integration.
