# Fixed-profile, fixed-support spatial refinement

## Decision

The [local challenge](junction_local_challenge_assessment.md) establishes small-
perturbation amplification on inherited fine-grid states, but a single-voxel
insertion changes physical size with grid spacing. Before revising the energy,
test whether a **common physical profile and smooth insertion** retain a negative
energy direction as discretization is refined. This frozen diagnostic precedes
further moving runs. It cannot qualify the original trajectory or an energy law.

## Profiles fixed before the response calculation

Use the two t=6 unseeded fine-grid sources from the preceding assay, with each
source's previously selected minimum-slope voxel as the physical origin. Preserve
and reproduce the original discrete slope and the original source hashes.

Define one continuous reconstruction per source using the original 0.01-spaced
fractions as coefficients of a tensor-product cardinal cubic B-spline, with no
prefilter, smoothing fit, clipping or data-dependent parameter selection. The
basis is nonnegative, C2 and partitions unity in the interior. Thus it preserves
positivity and the inherited partition error, but it **does not interpolate the
samples exactly**. Report its central fraction and center error relative to the
saved voxel; do not treat this smoothing as a repair of the original failure.
The same coefficient arrays and continuous function are used at every grid.
Analytic basis derivatives define the profile gradients.

Include a binary planar reference with u0=logistic(x/delta),
u2=logistic(-x/delta), u1=u3=0, using the same tension matrix and alpha=1.
This is a reference profile, not a fit to either failed interface.

The local physical domain is a square of side 0.24 centered at the selected
origin. All points needed for the reconstructions lie within the source grid;
reject boundary extrapolation. Evaluate cell-centered spacings
0.02, 0.01, 0.005 and 0.0025, without shifting or normalizing samples per grid.

## Insertion and observables

For each radius R in {0.03,0.06}, define a compact smooth bump
psi=exp(1-1/(1-r^2/R^2)) inside r<R and zero outside. Its peak in continuous space
is one; do not rescale it to the sampled maximum. The physical center, radius,
profile width, domain, material and all parameters stay fixed across spacings.

The insertion direction is v=(-psi*u0,-psi*u1,-psi*u2,psi).
Measure the discrete energy slope sum(mu_i*v_i)*dx^2, divided by the sampled
bump integral, to obtain a mean slope density. Also report the integrated slope,
bump integral, and potential/gradient-coefficient/gradient-flux/correction pieces.
The last two gradient pieces belong to one energy, not separate functionals.

Report the bump-weighted instantaneous growth coefficient L from the original
mobility on the absent-phase state. Any singular fraction within nonzero bump
support makes growth unresolved; do not clip denominators or exclude voxels.
A negative energy slope and positive growth are different observables. No finite
amplitude evolution or permanent instability is inferred from this test alone.

## Independent continuous energy comparison

Use the analytic profile and bump gradients to evaluate the directional variation
of the continuous energy directly in weak form:

- potential: (3/delta)*[(dc dot v)*g + c*(dg dot v)];
- gradient: (3*delta/2)*[(dc dot v)*sum(|grad u|^2)
  + 2*c*sum(grad u dot grad v)];
- correction: derivative of (3*mean(sigma)/delta)*e3(u).

Here grad v_i=-psi*grad u_i-u_i*grad psi for present phases, and grad v3=grad psi.
This uses no discrete Laplacian or discrete energy force. Evaluate the integral
with midpoint quadrature at spacings 0.00125 and 0.000625; compare both before
calling the continuous reference resolved. Normalization uses the corresponding
bump integral. This is an independently evaluated variation of the same energy,
not an alternative model. For the planar logistic profile also verify the
pointwise closed-form slope (3*mean(sigma)/delta)*u0*u2 and growth
-(3*mean(sigma)/delta)*(u0^2+u2^2), integrated with the same bump. The planar
energy identity is checked on the resolved continuous quadrature, with the
registered 2% plus 1e-6 tolerance; the algebraic pointwise identity is unit-tested.

## Qualification and reporting

Verify inherited pins and artifact hashes, reference energy/force reconstruction
at each sampled field, and all relevant tests before interpreting results.
Keep 1e-10 force and simplex tolerances; energy reconstruction tolerance 1e-11.
No production mechanics changes.

There are 3 profiles x 2 radii x 4 grids = 24 frozen cases. For each profile/radius,
require the two continuous quadratures to agree within 1e-6 + 2% of their larger
absolute mean slope. Require the finest two discrete slopes to agree within the
same rule and the finest discrete slope to agree with the finer continuous
reference. Require the finest two weighted growth values to agree by that rule
and to be resolved. Record bump-integral agreement separately using the same
relative tolerance with absolute floor 1e-12. Require agreement between finest-
grid bump integral and continuous quadrature. Do not drop a radius or grid.

A slope below -1e-6 is negative; above +1e-6 is positive; otherwise unresolved.
Only call a finite-support negative direction supported by refinement if its
numerical checks pass and both finest discrete and both continuous slopes are
negative. Do not infer a sign from an absolute tolerance alone. Positive resolved
slopes are also valid outcomes. Report mixed signs or failures as unresolved.
Observed error ratios are descriptive; do not claim a formal convergence order.

Retain original single-voxel failures separately even if reconstructed profiles
or wider perturbations have positive slopes. Compare radius dependence explicitly.
A reconstruction can remove a grid-scale feature, and a wider bump can include
stabilizing regions; neither observation establishes global material stability.
Report histories added=0 and developmental integration allowed=false.
