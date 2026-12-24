# Conditional contact reconstruction: prospective bounded benchmark

## Question and limits

Can one fixed reconstruction rule avoid the large area/gap errors in the
[mechanics/contact scorecard](mechanics_contact_scorecard.md) when its profile
assumptions are satisfied? Does it reject a specified departure from those
assumptions instead of assigning confident exchange?

This is a **conditional profile inversion**, not a general solution for contacts
between deforming cells. The existing fixtures are cylindrical radial profiles
times opposed axial logistic profiles. Their formula is known before this test;
the true radius, gap, orientation and position are withheld from reconstruction.
Using the same profile family for generation and inference is an inverse-model
check, not independent validation of that family in evolving tissue. No
experimental data, developmental histories or GPU trajectories are involved.

## One fixed reconstruction rule

For coordinate x, infer an axis n of unit length, center c, radius R and gap g.
Let s=n dot (x-c), r be distance from that axis, k=sqrt(2)/epsilon and sigma be
the logistic function. The assumed two cell fields are

$$
T(r)=\sigma\!\left(k(R-r)\right),\qquad
\widehat\phi_1=T(r)\,\sigma\!\left(k(s-g/2)\right),\qquad
\widehat\phi_2=T(r)\,\sigma\!\left(k(-s-g/2)\right).
$$

Only the three sampled phase fields, voxel axes and interface width enter
`embryo/contact_reconstruction.py`. The center has three fitted coordinates,
the normal two local-chart parameters, and R and g one each: seven unknowns.
The cell-centroid difference initializes the normal; the overlap centroid
initializes the center, and radial moments initialize R. One bounded least-squares
fit is run, with no multistart or threshold sweep.
Training and held-out locations are disjoint deterministic samples selected
from cell occupancy above 0.01, independently of ground-truth labels.

Fixed numerical rules, pinned in the candidate source before execution:

- Exactly 4,096 training points and 8,192 held-out points; seed 20261109.
  Insufficient support yields UNRESOLVED.
- At most 200 optimizer evaluations; ftol, xtol and gtol all 1e-11.
- Both held-out and full-support RMS field residual at most 1e-7 and maximum
  at most 1e-6. Full support means cell occupancy above 0.01, not the entire box.
- Scaled Jacobian smallest/largest singular-value ratio at least 1e-8.
  This is a local conditioning diagnostic, not a global uniqueness proof.
- Finite simplex fields with 1e-10 tolerance; a fitted contact disk must lie
  at least two voxel spacings within the sampled box.
- Normal-chart coordinates lie in [-3,3], radius between two spacings and
  0.9 times the shortest box width, and gap between zero and eight widths.

Failed input, fit, residual, rank or boundary checks yield **UNRESOLVED**.
Unresolved area and conductance/P are `null`, and exchange conversion must reject
them. They are never silently mapped to zero exchange. For an accepted fit,
g <= 1e-4*epsilon is operationally **CONTACT**, with area pi*R^2; otherwise the
result is **GAP**, with direct-contact area zero. This tiny gap tolerance is a
numerical convention for the noiseless assumed profile, not a biological
resolution limit or a claim that small physical gaps do not matter.

## Pinned fixture panel

The [configuration](contact_reconstruction_config.json) fixes 128 core cases:
two radii (0.15/0.2), two spacings (0.014/0.0105), four gap/width ratios
(0/0.25/1/4), four orientations and two subvoxel positions. Orientations are the
z and x axes and normalized (1,1,1) and (1,2,3); offsets are zero and
spacing*(0.23,-0.31,0.17). Width is 0.0425. Use the original voxel-centered
box, x/y in [-0.63,0.63] and z in [-0.84,0.84]. Rotate/translate analytic
coordinates before sampling; do not resample an existing field.

The evaluator alone knows sharp truth: area pi*R^2 for touching, zero for every
positive gap. Independently supplied 128-gon faces are checked with the existing
polygon intersection reference, which must agree with the circle to 1% and
give zero exchange at positive gaps. The reference faces never enter inference.

Sixteen off-model controls use radius 0.2, gap one width, both spacings and all
poses. Replace the normal coordinate s by
`s + 0.5*epsilon*(r/R)^2` before applying the opposed logistic profiles. This
introduces a curved separating surface while retaining a valid simplex and
positive gap. The planar/cylindrical fit is required to return UNRESOLVED in
every case. This single deformation is a guard against one failure mode,
not an exhaustive uncertainty model or proof of safe rejection in general.

## Acceptance, coverage and stopping

All limits are fixed before scoring. Preserve the existing operational
touching-area limit of 5% and inclusive positive-gap retention limit of 1% of
the estimator's matched touching area. A wrong CONTACT/GAP label also fails
even if its area happens to meet a tolerance.

Require **100% resolution of all 128 core cases**, including quarter-width
gaps, and correct status/area for each. Keep unresolved cases in every coverage
denominator. Require rejection of all sixteen off-model controls. An exception
is an operational failure, not successful off-model rejection. All-unresolved
core output fails. Pose and paired-spacing area discrepancies must be at most
5%. For nonzero offsets, the paired-spacing comparison also changes physical
translation because the offset is specified in voxel units; report it as a
combined mesh/sampling check, not pure spatial convergence.

Do not apply the old time/azimuth comparison gates here: no trajectory or
azimuthal contour is calculated. They remain requirements for an eventual
moving-field method. Fixed-profile fitting cannot waive moving-material
stationarity, timestep or extra-phase failures.

If this panel passes, claim only that a known noiseless profile can be inverted
without its true geometric parameters and that the one deformation is rejected.
General evolving-field reconstruction remains unqualified. If it fails, preserve
the failure and stop; do not automatically relax thresholds, tune widths or add
optimizer starts. Choose the representation or missing assumptions explicitly
before another benchmark. Neither outcome promotes developmental integration or
validates extracellular ligand transport.

## Execution and independent checks

Before scoring, `benchmarks/contact_reconstruction.py prepare` writes a protocol
receipt with the configuration, candidate parameters and hashes of candidate,
runner, protocol and independent reference sources. Execution rejects changed
pins. Use four CPU workers with BLAS/OpenMP thread counts one to avoid nested
oversubscription. Each case records field hashes, inferred geometry, statuses,
fit diagnostics and truth-side scoring separately; dense arrays need not be
stored because their analytic recipe is pinned. Checkpoints and outputs go to
the designated data4 `output/benchmarks/` directory.

Tests must check malformed/absent fields, unresolved-to-exchange rejection,
cell-label swap invariance and the truth-blind candidate input contract. An
independent saved-result audit must verify pins, regenerate field hashes,
recompute geometry/area/coverage and use a separately written profile evaluator
to reproduce residuals. Test fixtures and numerical paths are not embryos.
