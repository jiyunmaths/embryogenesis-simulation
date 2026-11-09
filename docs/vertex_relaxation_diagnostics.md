# Diagnose energy settling and correct the shape observation

## Decision and fixed data

The [free-vertex pilot](vertex_doublet.md) completed eight paths but failed
its registered qualification. Coarse meshes exceeded the late energy-span
limit. A separate node-based roundness statistic confused uneven vertex
spacing with physical shape. This follow-up asks what the **existing data**
can resolve before another mechanical simulation is considered.

Use every saved common mesh and every accepted-step diagnostic from the same
eight paths: 968 common-clock doublets, two preparations, two spatial meshes
and two timestep ceilings. There are no new trajectories, mechanical endpoints,
equilibrium roots, experimental datasets or developmental histories. The old
failure flags and 1e-4 energy-span threshold remain unchanged.
The count is of saved path/time records; some initial coordinates are identical
across timestep paths. These are not independent embryos or unique shapes.

The data have already been examined. This is a registered diagnostic of a
known failure, not a new blinded validation or an opportunity to retroactively
qualify the old panel. The decomposition, numerical tolerances and conditional
interpretations below are fixed before scoring the dissipation components.

[Configuration](vertex_relaxation_diagnostics_config.json),
[readout utility](../embryo/mesh_observables.py),
[analysis](../benchmarks/vertex_relaxation_diagnostics.py).

## Geometry that does not depend on vertex density

Represent the shared rim as a closed polygon. Its centroid and covariance
are integrals along the actual edges, weighted by arc length. For an edge
with endpoints p and q and length ell,

$$
\int x\,ds=\frac{\ell}{2}(p+q),\qquad
\int xx^{\mathsf T}\,ds
=\ell\left[\frac{pp^{\mathsf T}+qq^{\mathsf T}}{3}
+\frac{pq^{\mathsf T}+qp^{\mathsf T}}{6}\right].
$$

After summing edges, divide by perimeter and subtract the centroid's outer
product to obtain the covariance. Its two largest eigenvalues define a wire
moment ratio; its smallest-eigenvalue direction defines a fitted plane. The
ratio is a geometric descriptor, not an exact ellipse-axis estimator.
Splitting an existing straight edge leaves the polygon and these integrals
unchanged, providing a direct invariance test.

On each of the 968 saved rims, split every edge at the fixed fraction 0.37
and repeat the readout. This is the identical physical polygon with additional
points on its existing straight segments: 1,936 readouts of 968 geometries,
not a new ensemble of shapes. Here 968 denotes saved records, including repeated
initial geometries. Store compact differences, not duplicated meshes.

Secondary circle readouts use arc-length quadrature rather than equally
weighted vertices. Their fitting objective approximates a continuous line
integral. Report both vertex radial range and the full polygon radial range:
the latter includes the nearest point inside each straight edge. Circle fits
are observations only. They do not constrain the mechanical motion or replace
the original failed roundness gate.

## Does the energy loss match the modeled dissipation?

Keep the late window exactly t=50 to 60. Let

$$
L=E(50)-E(60),\qquad
Q_{\mathrm{full}}=\sum_{k\in[50,60)}\delta t_k D_k,\qquad
D_k=\frac{1}{\mu}\sum_i m_i\|v_i\|^2.
$$

Each delta t is an **actual accepted interval**, including any backtracking.
D is the gradient-flow dissipation rate at that interval's starting state.
The sum uses all accepted-step diagnostics, rather than only the half-unit
snapshots. The independent reader also reconstructs E, gradients, volumes,
the area-weighted constraint projection and D at every saved common mesh.

Require the loss and budget to be positive above 1e-12 of initial energy
before interpreting relative errors. Compare abs(L-Q_full)/max(L,Q_full)
with a fixed 5% budget. Scaling by initial energy would hide an error as large
as the late loss itself. Euler stepping and volume retraction need not close
this continuous identity to roundoff. Report the accepted-rate trapezoidal
estimate separately, using the reconstructed final dissipation rate.

At each spatial mesh, compare L and Q_full between the two timestep paths,
using their maximum magnitude as denominator and a 1% tolerance. Passing
position/area comparisons in the parent study does not guarantee accurate
rates or dissipation.

## Where is the remaining motion?

Recompute the projected velocity on the common half-unit clocks using the
unchanged archived mechanical equations. This evaluates a vector field; it
does not advance a trajectory. Vertex friction masses count each physical
triangle once, including the shared interface once.

Partition nodes into free-surface interior, shared-interface interior and
the rim junction. For the first two groups, form a local normal by summing
oriented incident triangle area vectors. Split velocity into the component
along this normal and its orthogonal tangent component. At the rim there is
no unique surface normal: retain total rim dissipation and separately describe
its split along the local unit-edge-bisector tangent and across that tangent.
The tangent is the normalized difference of the two unit vectors pointing
from a rim vertex to its two edge neighbors; its sign is immaterial.

Each orthogonal component contributes a nonnegative rate m*norm(v_component)^2/mu.
Their sum must recover total D to relative error <=1e-10. The chosen discrete
normals and tangents are observation frames. A tangential vertex displacement
can change a finite triangulation; it is not an exact continuum reparameterization
or proof of an unphysical artifact.

Integrate these component rates over the **saved common clocks**. Their sum
is Q_sampled, not automatically Q_full. Compare abs(Q_sampled-Q_full)/Q_full
with 5%. If this fails, report sampled rate profiles and an unresolved dense-time
allocation; do not present sampled component fractions as the fraction of all
late dissipation. This matters when a large timestep excites rate fluctuations
that are small in position but insufficiently sampled in time.

## Fixed interpretation and stopping rules

Source velocity and dissipation recomputation must agree within 1e-10 absolute.
Analytic wire moments must agree after edge subdivision within 1e-10 relative;
secondary circle readouts within 1e-8 for the registered near-circular fixtures.
Unit tests additionally check rigid transformations, scaling and invalid
boundaries. These qualify the observation utility, not the embryo model.

For each path, only interpret dissipation allocation when the positive-budget,
energy-closure and snapshot-coverage checks pass and its paired timestep paths
agree in late loss and full dissipation. Otherwise the allocation is unresolved.
Conditional descriptive labels are fixed as follows:

- If at least 80% of sampled late dissipation is in free/interface tangents
  and the rim tangent, while late contact-area span/target area and wire moment
  ratio span are both <=0.001, call it **compatible with mesh redistribution**.
  This supports a bounded explanation; it does not prove the motion is pure
  mesh gauge or change an old failure into a pass. Small changes in these
  measured area/rim observables do not establish that every aspect of the
  free cell surfaces has stopped changing.
- If at least 80% is in free/interface normals and directions transverse to
  the rim tangent, call it **geometry-direction dominated** in these frames.
- Otherwise report mixed directions. If coverage or accounting fails, report
  unresolved allocation even if the sampled fractions look decisive.

Unchanged parent data hashes allow reuse of the existing saved-checkpoint
intersection audit; there is no reason to repeat millions of triangle tests.
An independent reader checks the new geometric integrals, energy accounting,
velocity partition and classifications without importing project model code.
Preserve every failed or unresolved check and the old qualification status.
One bounded saved-data analysis and its audit close this diagnosis. No duration
extension, tension sweep, refit, developmental integration or experimental
prediction is authorized by this diagnostic design.

## Result: shape observation corrected and two relaxation issues separated

The saved-data analysis completes all eight paths in **7.95 seconds**, with
zero new trajectories. All **38 focused tests** pass. On all 968 saved rim
records, the exact line-integral observations survive the fixed edge
subdivision: maximum normalized wire discrepancy is 1.12e-15 and maximum
secondary circle discrepancy is 5.56e-16. The reusable observation utility
therefore fixes the vertex-density defect for the tested geometric domain.
This does not change any flag in the original pilot.

Six paths pass energy closure, snapshot coverage and paired-clock checks.
Their late dissipation is overwhelmingly tangential in the specified discrete
frames: **99.9714%–99.9961%** lies in free/interface tangents and the rim tangent.
About 72.6%–73.7% is carried by free-surface interior tangents and 26.3%–27.4%
by the rim tangent. Over t=50–60, contact-area span is at most 0.0125% of the
Young target, and the exact wire moment ratio changes by at most 0.000381.

These six comprise both clocks for the coarse control, coarse distorted
preparation and fine control. Their largest accepted energy-budget defect is
0.00939% of the late loss, and largest common-snapshot quadrature discrepancy
is 0.0180% of the accepted dissipation. The coarse energy decrease is therefore
quantitatively accounted for by the model's remaining motion, predominantly
in tangential directions, while these area/rim observables change little.
This supports the registered **compatible with mesh redistribution** description.
It does not prove pure parameterization motion: tangential movement can change
facets and their energy, and the local frames are discrete approximations.
The original coarse energy-span failure is retained.

### A rate-level timestep failure hidden by position agreement

Both fine distorted paths remain unresolved under the paired-clock rule:

| Fine distorted preparation | dt ceiling 0.02 | dt ceiling 0.01 |
| --- | ---: | ---: |
| Actual late energy loss L | 0.0012256907 | 0.0012256320 |
| Accepted-clock late dissipation Q_full | 0.0035597394 | 0.0012256672 |
| Q_full/L | 2.904272 | 1.0000287 |
| Relative energy-budget defect | 65.568% | 0.00287% |
| Sampled-versus-accepted dissipation discrepancy | 17.476% | 0.00536% |
| Conditional allocation | Unresolved | Unresolved: paired-clock gate fails |

The two paths agree in their late energy loss to about 0.00479%, but differ
in integrated dissipation by **65.57%**. The larger-step path also fails
snapshot coverage, so its sampled direction fractions cannot be interpreted
as the allocation of total late dissipation. The smaller-step path closes its
own budget; one such path does not establish dissipation convergence when its
registered partner fails. Both keep the unresolved label.

The source force evaluations reproduce the saved velocities and dissipation;
the original study already showed close position/area agreement. Thus those
position-based checks missed an energy-rate integration problem. The present
data do not identify its precise unstable mode or prove a particular solver
repair. Further numerical qualification must include the dissipation identity,
with a smaller-step comparison or another separately qualified integrator.

![Accepted energy budgets and conditionally interpretable dissipation directions](images/vertex-relaxation-diagnostics.png)

## Independent audit and decision

The independent reader verifies all 968 saved projected-velocity states,
1,936 geometric observations, eight accepted-clock budgets and four
timestep comparisons without importing project model code. It reproduces
the six conditional mesh-redistribution labels and two unresolved labels,
with no final discrepancies. Maximum literal velocity discrepancy is 1.37e-15
and dissipation discrepancy 1.39e-17. It reuses the prior intersection audit
through unchanged data hashes; no triangle panel or trajectory is rerun.
The final independent reader takes 5.51 seconds with four workers.

Two earlier reader-only attempts are preserved: one excluded dimensionless
closure-error fields from physical integrated rates, and one corrected the
construction of a final-rate expectation that differed by 1.36e-20. The
original scripts/receipts remain archived. No scientific source, threshold,
parent result or trajectory changed during those corrections.

The readout correction and drift diagnosis are complete. **The original
mechanics pilot remains unqualified.** Coarse drift is associated mainly with
mesh redistribution in the measured frames; the fine distorted larger-step
trajectory has an additional dissipation-budget failure. The next numerical
decision should target that one preparation's rate-level timestep agreement
with the corrected geometry observations. A longer duration, another tension
panel or developmental integration does not follow automatically.

Frozen inputs, code, observations, receipts and this report are in
[the data4 diagnostic directory](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/free-vertex-relaxation-diagnostics-v1).
See [the source review](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/free-vertex-relaxation-diagnostics-v1/analysis/review.json)
and [the final independent review](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/free-vertex-relaxation-diagnostics-v1/analysis/independent_review.json).
The immutable pre-analysis design is `source/registered_design.md` there.
