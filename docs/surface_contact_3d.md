# Full-3D audit of the independent-tension candidate

The [axisymmetric screen](surface_contact_tension_assessment.md) found compaction
and candidate stationary states at 2x and 4x free-surface tension. This bounded
audit selects **2x**, with the unchanged 1x baseline, to test whether the result
survives a Cartesian grid and one imposed non-axisymmetric distortion. It does
not rerun an embryo, replace production mechanics or claim general stability.

## Equations and preparations

Use exactly the experimental three-phase energy, simplex constraint and smooth
occupancy-volume convention in the [preceding protocol](surface_contact_tension.md).
Here the volume element is Cartesian $dx\,dy\,dz$. Cells have $k_1=k_2=1.5$;
the medium has $k_m=2f-1.5$, with $f=1$ or 2. The contact tension is fixed while
free-surface tension changes. All fields and reductions are float64. No
chemistry, division, ligand transport, polarity or additional attraction is used.

Initialize the supplied-cap preparation with geometric parameter 0.75, at
target radius 0.2, interface width 0.0425, volume stiffness 48 and mobility 2.
These are the preceding screen's parameters. Construct two starting shapes:

- **Unperturbed:** the same analytic cap shape, independently matched to the
  target occupancy volume on the Cartesian grid.
- **Elliptic:** evaluate that shape at $(x/s,sy,z)$ with $s=1.08$ and rematch
  its discrete occupancy volume. This stretches one transverse axis and
  contracts the other. The continuum map has determinant one; small discrete
  volume differences are removed explicitly during initialization.

This is an imposed elliptic deformation, not spontaneous symmetry breaking.
It breaks continuous rotational symmetry but retains reflection symmetries,
including the cell-exchange symmetry about $z=0$. It tests one transverse mode,
not all unstable modes. No field averaging, rotation or symmetry constraint is
applied during integration. Registration is in the
[configuration](surface_contact_3d_config.json).

## Fixed panel and resources

Two gains × two preparations × two timesteps give **eight paths** and four
same-preparation timestep pairs. Use one Cartesian mesh, spacing 0.014, with
$x,y\in[-0.63,0.63]$ and $z\in[-0.84,0.84]$: 90×90×120 voxels. Timesteps are
0.0009375 and 0.00046875. All paths stop at $t=30$, observed every 0.3; save full
fields over $t=27$–30. There is no extension after a failed criterion.

One GPU worker uses PyTorch-owned arrays and volume reductions with custom
CUDA mechanics. This implementation is separate from the existing GPU backend.
CUDA compilation uses no fast math or fused multiply-add. CPU diagnostics and
an independent NumPy reference use the same finite-volume energy. The explicit
3D diffusion restriction is checked before stepping. Resources are capped at
two CPU cores and 8 GiB RAM, no swap; all new data go to data4.

Before launch, verify the CUDA update against eight NumPy steps at the actual
grid for all four gain/preparation combinations, with maximum field discrepancy
<=1e-10. Record GPU, compiler, binary and tested-source hashes. At every completed
path, independently repeat eight steps from the saved endpoint with NumPy and
CUDA. A fresh GPU object must also exactly reproduce the uninterrupted GPU
eight-step continuation. These are short reference/restart gates, not full-window
CPU equivalence. Paired timesteps remain necessary.

## Readouts and numerical acceptance

Preserve the previous numerical limits: sampled volume error <=5%, boundary
occupancy <=1e-8, simplex discrepancy <=1e-12, no phase below -1e-14, and sampled
energy increases <=1e-10. Record connected high-phase cores, projected rate at
diagnostic timestep 1e-4, centroids and energy. All observations are every 0.3;
do not describe these as continuous extrema. Require one $u_i\geq0.9$ core per
cell, each at least 5% of target volume, with no overlapping high-phase cores.

Measure geometry in eight fixed azimuthal sections, applying the preceding
cap estimator to each interpolated section. The $z=0$ plane is specified by
the preparation, not fitted from the tension. Report the mean angle and its
azimuthal spread only if all eight sections resolve. This is a cap-based proxy,
not a calibrated cortical angle. Its validity is restricted to the registered
symmetric doublets; arbitrary deformed tissues require a different estimator.

Clock comparisons use every saved late-window field and observation: maximum
field difference <=0.01, relative volume difference <=0.005, separation / R
difference <=0.01 and mean-angle difference <=1 degree. Resolved/unresolved
classification must agree. Two unresolved angles do not establish agreement in
angle value. All saved fields must reproduce their recorded observations.

For unperturbed paths, compare with the preceding axisymmetric supplied-cap
case at matching spacing, gain and clock. Verify all original hashes and use
the same physical observation times. The maximum late-window differences must
be <=0.03 for field, <=0.005 for relative volume, <=0.03 for separation / R and
<=3 degrees for mean angle. Rotate the saved axisymmetric field into Cartesian
coordinates by declared linear interpolation; this comparison includes that
interpolation error. Outside the cylindrical reference domain use pure medium.
No alignment or fitting to the Cartesian result is allowed. Differences in
outer domain shape remain limited by the measured boundary-occupancy check.
This cross-representation audit is **not full-3D spatial convergence**.

## Perturbation response and scientific decision

For each cell calculate the transverse covariance of occupancy, $C$, and

$$
Q=\frac{\sqrt{(C_{xx}-C_{yy})^2+4C_{xy}^2}}{C_{xx}+C_{yy}}.
$$

This normalized ellipticity is independent of the chosen transverse azimuth.
Require initial $Q\geq0.05$ in each perturbed cell so the challenge is resolved.
For return, both cells must lose at least 90% of their initial $Q$, have
$Q\leq0.01$ throughout the late window, and have late angle spread <=1 degree.
Compared with the **time-matched unperturbed 3D path** at the same gain/clock,
the perturbed path must have late field discrepancy <=0.02, separation / R
discrepancy <=0.02 and mean-angle discrepancy <=1 degree. Restoration toward
a moving reference is distinguished from equilibrium.

Stationarity separately requires maximum projected rate <=1e-4 throughout the
late window. Compaction requires a 2x-minus-1x mean-angle increase >=5 degrees
and reduced separation, for both preparations and clocks, with intact interiors
and numerical acceptance. We do not require the baseline to become stationary
or use a baseline failure to hide a qualified candidate outcome.

Before claiming a full-3D **candidate** mechanical capability, require the
2x paths to pass numerical agreement, cross-representation checks where
applicable, the finite elliptic-restoration screen, and stationarity. If these
fail, preserve that failure and diagnose it; do not select a stronger gain or
longer horizon after observing the outcome. Even a pass is limited to supplied
two-cell preparations and one perturbation. Experimental tension calibration,
full-3D mesh refinement, broader mechanical modes, transport recalibration and
multicellular development remain open. No new developmental history is added.
