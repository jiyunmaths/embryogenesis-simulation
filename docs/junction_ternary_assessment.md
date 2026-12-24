# Ternary-overlap screen: candidate selected for moving qualification

Completed 8 November 2026. **Alpha=1 is the smallest tested strength that clears
the saved-state screen and supplementary precision audit.** It preserves binary
profile energies and motion, removes the tested local proportional-insertion
energy weakness, and makes the local infinitesimal extra-phase growth coefficient
negative throughout the evolving region in every saved state. This qualifies a
candidate for a moving test; it does not qualify multicell or developmental
mechanics.

## What changed and why

The [registered candidate](junction_ternary.md) adds energy proportional to the
sum of all triple products of phase fractions. Its added resistance to an absent
phase decreases linearly as the minor fractions become small, while the previous
four-phase penalty decreased quadratically. This addresses the dilute-interface
counterexamples without increasing the previous coefficient indefinitely.

The new term is zero on an exact two-phase interface. Its active-phase forces
and velocity there are unchanged, so the binary profile tensions remain intact.
Absent-phase forces increase intentionally. Unlike the quartic penalty, the
new term **changes three-phase energy and motion**. The existing saved junctions
are not equilibria of this candidate, and their previous angles cannot be reused
as qualification evidence for it.

## Registered results

| Strength alpha | Broad probes passing | Minimum local insertion slope density | Maximum local growth coefficient | Eligible after the main screen |
| ---: | ---: | ---: | ---: | :--- |
| 0 | 0/24 | -2.4841 | +48.9532 | No |
| 0.03 | 24/24 | -1.6116 | +44.7533 | No |
| 0.1 | 24/24 | -0.09810 | +34.9534 | No |
| 0.3 | 24/24 | -0.00006078 | +6.9539 | No |
| **1** | **24/24** | **+0.00051671** | **-46.1512** | **Yes, confirmed by precision audit below** |
| 3 | 24/24 | +0.00158295 | -140.3432 | Yes under main gates only |
| 10 | 24/24 | +0.00531479 | -467.7191 | Yes under main gates only |

The local slope measures the cost of adding a small fourth-phase fraction while
reducing the three existing fractions proportionally. A negative value exposes
an energy-lowering direction. The local growth coefficient is the leading rate
of a small fourth-phase perturbation under the existing mobility. Negative
values indicate instantaneous decay in that limit at the saved state, not a
long-term stability theorem for changing geometry.

At alpha=1:

- All 24 broad insertion probes pass energy, derivative, polynomial and
  integrated-growth checks. Insertion-energy slopes are +0.87366 to +1.03169.
- All twelve states have positive local energy derivatives and negative local
  growth coefficients across the entire evolving disk, without excluding tails
  or a boundary strip. This covers 47,712 voxel-state observations, not independent
  biological samples.
- Removing the extra phase from all four seeded endpoints lowers energy by
  0.003525–0.003570.
- All twelve binary fixtures preserve exact energy, active force components and
  velocity. Both planar insertion controls also pass. Across all seven strengths,
  all 84 binary fixtures preserve these quantities.

The twelve unseeded states comprise three times in four mesh/clock paths. No new
trajectory or developmental history was generated. Only alpha=1 received the
supplementary weakest-point precision audit; strengths 3 and 10 are not promoted
as separately verified alternatives.

## Numerical issue found and resolved before confirmation

Although all original derivative checks passed their registered absolute-error
tolerance, inspection found wrong-sign finite-difference estimates at the twelve
weakest local points for alpha=1. Their minor fractions are near 1e-6, whereas
the original perturbation is 1e-5. That step is too large to resolve the local
linear response. The energy derivative of one voxel is also smaller than the
old absolute tolerance of 1e-6, so that check alone could conceal a sign error.

The separately registered [precision audit](junction_ternary_precision.md)
independently evaluates the affected voxel potential and incident face energies
in 70-digit arithmetic, without calling a force routine. It uses fixed amplitudes
1e-5 through 1e-11 and requires positive, converged derivatives at the last two
amplitudes. All twelve cases pass. The maximum final relative discrepancy from
the original analytic slope is 1.36e-11; a separate high-precision derivative
agrees within 1.96e-11 relative.

For one fine-grid state, the analytic one-voxel slope is +5.16715e-8. The
second-order estimate at 1e-5 is -5.08353e-7, even in high precision; at 1e-11
it converges to +5.16715e-8. Thus the original sign discrepancy is truncation
error from a perturbation that is too large, not evidence of an incorrect
variational force. Small global energy differences would also suffer cancellation
in ordinary precision, which is why the audit uses a local stencil and high
precision. The original screen and tolerance were not rewritten. Future weak-tail
checks should require sign-aware, amplitude-converged derivative verification.

## Verification and remaining limits

All **49 focused tests pass**, including the original 46 and three independent
local-energy stencil checks covering interior, edge and corner locations.
All 266 main-screen derivative/polynomial checks pass under their original
criteria. The zero-strength slopes reproduce the previous diagnostic within
5.21e-18.

The main screen completed in 8.57 seconds and reproduced exactly in 8.65 seconds,
with all 55 pins verified. The precision audit completed in 0.16 seconds and
reproduced exactly in 0.13 seconds, with all 62 pins verified. Source/artifact
hashes verify; the main study has no failure files. The
[review archive](../archive/study-reviews/2026-11-08-junction-ternary/)
contains both protocols, reports, test logs, manifests and reproduction records.
Full outputs are at
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/junction-ternary-20261108`,
with the additive audit under `local-precision/`.

The maximum change in an active-phase rate at alpha=1 is **9.516 model fraction
units per model time** on the saved states. This is a substantial modification
of junction motion. Binary preservation does not imply preserved finite-width
junction angles, minimal deformation or an acceptable eventual equilibrium.
The coefficient is selected for this synthetic benchmark, not experimentally
calibrated. The tests probe specified insertion directions and instantaneous
growth; they do not establish all-mode stability or general validity for a
three-dimensional multicell packing.

**Next:** register and run seeded/unseeded moving-junction qualification at
alpha=1, with matched mesh and timestep comparisons, exact energy/force checks,
independent tangent-angle readouts and extra-phase decay/stationarity gates.
Reassess local insertion/growth on the relaxed candidate fields. Controlled
interface-width and boundary checks remain necessary before promotion to
volume-constrained cells, packing or developmental mechanics. No production
backend or old study outcome has changed.
