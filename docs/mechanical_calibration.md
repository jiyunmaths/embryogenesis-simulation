# Passive mechanical calibration before further shape claims

The [CPU follow-up](review_followup_assessment.md) found that small cells retain
low phase-field peaks at fixed interface width after grid refinement, and that
its nominally touching doublets actually started with separated phase=0.5
surfaces. This study separates intrinsic single-cell relaxation from the fate
of a supplied contact. It is a synthetic calibration assay, not new embryo
histories or an experimental fit.

**Scientific chemistry policy:** retain full ligand amount dynamics and the
inherited ligand stock in subsequent scientific assays. Quasi-steady chemistry
remains a diagnostic comparison until it demonstrates preservation of the
relevant transient and pattern selection. The existing moving/dividing GPU
study already evolves full ligand and its finite reservoir; it is unchanged.
This calibration itself advances mechanics only.

## Prospective comparisons

Use occupancy-equivalent cell radii R=0.4 and 0.2, with each cell's discrete
occupancy volume initialized to 4*pi*R^3/3. Compare four preparations:

| Preparation | Initial condition | Question |
| --- | --- | --- |
| Isolated | One volume-matched cell at the origin | Does its phase peak fall without a neighbour? |
| Separated | Two centres separated by 2R, as in the prior assay | Is the old result reproduced under the new measurements? |
| Tangent | Two actual, interpolated phase=0.5 surfaces tangent at the origin | Does a supplied point contact persist or open? |
| Overlap | Actual axial phase=0.5 gap = -0.25R | Does a supplied finite patch persist, grow or disappear? |

For tangent and overlapping pairs, jointly solve the volume constraint and
the **interpolated** axial isosurface gap. Analytic contour radii do not define
the contact on the discrete lattice. Measure the line at y=z=0 using trilinear
interpolation, and record the resulting crossings and initialization error.
The overlap is chosen prospectively to give the smaller cells an approximately
two-voxel-or-larger initial intersection rim on grid 120. A tangent pair has
no finite initial rim. Neither initialization guarantees a shared cortex or a
biologically meaningful contact angle.

Run all eight preparations on grid 120 at dt=0.001875 and 0.0009375. Repeat
all four R=0.2 preparations on grid 160 at both timesteps: **24 new paths**.
Every path stops at t=1.5, with observations every 0.075. There is no automatic
extension to equilibrium and no parameter search after seeing the outcomes.

Keep the box [-2.24,2.24]^3, epsilon=0.085, surface tension=1, adhesion=4,
repulsion=3 and volume stiffness=12. Use the existing CPU development-reference
mechanical update, including float32 visible fields and float64 phase carry.
Disable chemistry, biological growth, division, polarity and material feedback.
New setup and observation modules are additive; pinned kernels are unchanged.

## Measurements and acceptance

Save the initial and final effective geometry, all observation rows, phase and
carry fields, target volumes, setup tolerances and code/input hashes. Report:

- occupancy volume, phase peak and epsilon/equivalent-radius;
- actual axial gap, centre distance, intersection rim and isosurface tangent
  angle when resolved, plus diffuse shell overlap and energy partitions;
- independent float64 force residuals on both effective and visible fields,
  their discrepancy and directional energy-dissipation diagnostic;
- late observable drift, cell-core connectivity, boundary occupancy and clipping.

Numerical acceptance requires finite phase/carry, no clipping, volume error
below 5%, singly connected phase>=0.5 cores, radius at least four voxels and
boundary occupancy below 1e-8. Initial volume and gap constraints must meet
1e-9 relative and 1e-9 absolute tolerances, respectively. Same-grid timestep
pairs require maximum effective-field difference below 0.01, relative volume
difference below 0.5% and centroid difference below 1% of R. Failures remain
visible; no branch is dropped to obtain a pass.

Contact loss, unresolved angles and continued relaxation are scientific
outcomes, not numerical failures. In particular, a valid state can have no
shared phase=0.5 interface. Angles are geometric proxies measured from surface
normals, never substituted from a planar tension formula.

Late relative drift below 1% over the final 0.3 units and independent maximum
force below 1e-4 on both field representations define only a **candidate
equilibrium screen**. Passing this finite screen does not prove equilibrium;
failing it forbids an equilibrium interpretation. Report the residuals even
when observable drift is small. Energy changes are diagnostic because the
unchanged update evaluates its force using mixed visible-field arithmetic.

Compare grids through physical observables, without interpolating endpoint
arrays for a convergence claim. Grid refinement at fixed epsilon tests spatial
resolution, not the adequacy of epsilon/R or a sharp-interface limit. No claim
of embryo compaction, sorting or tissue-axis formation follows from this assay.

## Execution and decision rule

Outputs go to
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/mechanical-calibration-20261107`.
Use two low-priority CPU workers, single-thread numerical libraries, hidden GPU
devices and an 8 GiB memory cap. Run short engineering probes before production.
Keep the active GPU study's code, protocol, service and resource settings intact.

First decide whether the supplied contacts remain resolved and whether isolated
small cells show the same phase-peak deficit. If outcomes depend on preparation
or remain transient, state that limit. Any later adhesion fit, epsilon/R study,
longer relaxation or mechanics-backend change requires a separately recorded
decision rather than an outcome-dependent alteration of this run.
