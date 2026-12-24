# Fixed-profile refinement: smooth finite-support directions are positive

The registered frozen test completed all 24 discrete cases and 12 continuous
quadrature evaluations in 1.28 seconds on 2026-11-08. **All six profile/radius
comparisons pass their numerical gates; none retains a negative energy direction.**
The smooth insertions have positive energy slopes and negative bump-weighted
instantaneous growth coefficients. This limits the scope of the earlier
single-voxel failure; it does not erase it or qualify the material for development.

## Registered result

Two fixed continuous reconstructions of the failing saved fields and a planar
reference were sampled at h=0.02, 0.01, 0.005 and 0.0025. Perturbation radii
0.03 and 0.06, physical domain, interface width and coefficients were held fixed.
The continuous energy variation was independently evaluated from analytic profile
and bump gradients at quadrature spacings 0.00125 and 0.000625.

| Profile | Radius | Finest discrete mean energy slope | Continuous mean energy slope | Finest mean instantaneous growth |
|---|---:|---:|---:|---:|
| Planar reference | 0.03 | +33.91086 | +33.90971 | -72.18587 |
| Planar reference | 0.06 | +31.16311 | +31.16037 | -77.69283 |
| Source parent dt=2.5e-5 | 0.03 | +23.35794 | +23.34508 | -49.86320 |
| Source parent dt=2.5e-5 | 0.06 | +24.95834 | +24.95324 | -60.20445 |
| Source parent dt=5e-5 | 0.03 | +23.36466 | +23.35181 | -49.88230 |
| Source parent dt=5e-5 | 0.06 | +24.96088 | +24.95578 | -60.21626 |

Energy slopes are divided by the bump integral; growth is the bump-weighted
initial relative rate under the original mobility. These are model quantities,
not measured embryo rates. Negative mean growth describes the initial total-
amount response, not a completed decay trajectory, every individual voxel,
or global stability against all perturbations.

All 24 discrete energy slopes are positive. The finest discrete slopes differ
from the continuous reference by at most 0.0552%, below the registered 2% plus
absolute tolerance. The two continuous quadratures, finest discrete pair,
bump integrals and weighted growth comparisons all pass. The planar closed-form
energy and growth checks also pass. No formal order of convergence is claimed.

## What changed relative to the original failure

The fixed continuous reconstruction uses nonnegative cubic B-spline weights and
preserves the partition of fractions, but is not an exact interpolant. The
largest central fraction change is 0.0079994 (about 0.8 percentage points).
Both this smoothing and replacing the single-voxel perturbation by a finite-
support bump can affect the sign. The registered positive result alone cannot
assign the sign change to either factor.

An explicitly **post-hoc matched diagnostic** therefore changes these two factors
separately on the same original h=0.01 physical nodes, with the same local crop.
The original voxel slope is reproduced before interpreting the comparison.
For the source inherited from parent dt=2.5e-5:

| Field | Insertion support | Mean energy slope | Mean instantaneous growth |
|---|---|---:|---:|
| Original | Single voxel | -4.67191 | +9.76073 |
| Original | Smooth radius 0.03 | +22.84461 | -49.06981 |
| Original | Smooth radius 0.06 | +24.66267 | -59.70635 |
| Reconstructed | Single voxel | +12.79903 | -26.16228 |
| Reconstructed | Smooth radius 0.03 | +23.63830 | -50.63996 |
| Reconstructed | Smooth radius 0.06 | +25.03105 | -60.48572 |

The other source has the same sign pattern: its original point slope/growth
are -4.61701/+9.64646, while all other matched directions have positive slopes
and negative mean growth. These are additive diagnostics, not replacement gates
or a newly accepted moving experiment. Their node placement differs from the
cell-centered registered refinement grids, so their scalar values need not be
identical to that panel's h=0.01 values.

Thus broadening the insertion alone changes its averaged sign on the original
field, and smoothing the field alone changes the sign at the selected voxel.
The verified original discrete weakness is spatially localized and sensitive
to the local profile. It is not reproduced as a negative finite-support direction
in the tested smooth profiles. This does not prove that the weakness is merely
roundoff, that every narrower direction is stable, or that spatial refinement
of the full moving calculation would eliminate it.

## Verification and preserved evidence

All 83 focused tests pass, including independent finite-difference checks of
analytic profile/bump gradients, the continuous energy variation, positivity
and partition of unity, and the planar reference. Maximum energy/force
reconstruction discrepancies across the panel are 5.56e-17 and 1.46e-13;
maximum partition error is 2.80e-14.

The [additive reproduction script](../archive/study-reviews/2026-11-08-junction-profile-refinement/reproduce.py)
verifies all 107 source/evidence pins and saved artifact hashes, reproduces the
complete registered report exactly, and exactly reconstructs all saved fields
and analytic gradients. See [verification](../archive/study-reviews/2026-11-08-junction-profile-refinement/verification.json)
and the separately labeled [matched diagnostic](../archive/study-reviews/2026-11-08-junction-profile-refinement/matched_diagnostic.json).
The [protocol](junction_profile_refinement.md), original failures and prior
moving challenges remain unchanged.

Data: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/junction-profile-refinement-20261108`.
This was a frozen CPU calculation with no long-running service, no chemistry,
no division and zero new developmental histories. Production mechanics is unchanged.

## Decision

Close this bounded refinement test as a numerically qualified positive result
for the specified smooth directions. Do not reinterpret it as acceptance of
alpha=1 or as a reason to discard the original local amplification.

Before choosing a larger correction or another energy, the next useful test is
short matched moving continuation of original and reconstructed interfaces:
does the localized weakness reappear under the same mechanics? Track the full
local insertion-slope map as well as the imposed perturbation, with sham and
clock controls. If smoothing only delays regeneration, it is not a mechanical
remedy. This would still precede full-window spatial, stationarity and boundary
qualification, multicell packing or developmental integration.
