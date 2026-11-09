# Free deformation of a bonded three-dimensional doublet

## Question and limits

The [analytical cap test](cap_doublet.md) verified a shape family with one
mechanical coordinate. This test asks whether explicit closed triangular cell
surfaces recover the expected tension balance when **every vertex has three
moving coordinates**. Free surfaces, the contact rim and the shared interface
can all change shape. A spherical exterior, flat interface and axial symmetry
are not constraints on the motion.

The observable is the changing contact area and three-dimensional geometry,
including return from one specified elliptical and nonplanar distortion.
The independent comparison is the continuum Young-balance doublet at the
same volumes and tensions. Numerical checks include force derivatives, volume
constraints, energy descent, mesh quality and mesh/timestep comparisons.
This is a bonded-doublet mechanics pilot, not an experimental prediction.

The two cell meshes initially share an actual set of vertex IDs and triangles.
This **bonded topology is fixed**. Contact nucleation, detachment, film drainage,
neighbor exchange, division and extracellular fluid dynamics are not modeled.
No remeshing, shape fitting, symmetry projection or contact-angle resetting
is used to make the trajectories relax. Positive volume and closed edge
incidence alone do not prove that a mesh is free of self-intersection.

The source is [the vertex utility](../embryo/vertex_doublet.py), the runner is
[the bounded benchmark](../benchmarks/vertex_doublet.py), and all prospective
inputs are in [the configuration](vertex_doublet_config.json).

## Surface forces and exact volume constraints

Let X contain all vertex coordinates. Each cell has a closed, outward-oriented
surface, and the shared interface belongs to both cell boundaries with opposite
orientation. Its physical surface-energy cost is counted once:

$$
E(X)=\gamma_m\left[A_{1m}(X)+A_{2m}(X)\right]
     +\gamma_{cc}A_{12}(X),\qquad V_1(X)=V_2(X)=V_*.
$$

Areas are sums of Euclidean triangle areas. Volumes are oriented tetrahedral
sums over each complete closed boundary. Their derivatives are evaluated with
respect to the actual coordinates. The parameters gamma_m and gamma_cc are
effective free-surface and cell-contact tensions, not separate molecular
adhesion measurements. Both are constant here; chemistry and polarity do not
change them during this qualification.

A vertex's friction weight is one third of the area of each incident physical
triangle, summed with the interface counted once. Repeating these weights for
x/y/z defines a diagonal matrix M, and W=M^-1. This represents a chosen local
surface-friction law. Weighting by area prevents refining the mesh from simply
slowing motion because more vertices represent the same surface.

With g=grad(E) and the two-row volume Jacobian G, the projected velocity is

$$
\lambda=(GWG^{\mathsf T})^{-1}GWg,\qquad
\dot X=-\mu W\left(g-G^{\mathsf T}\lambda\right).
$$

The two multipliers enforce zero instantaneous volume change: G dot(X)=0.
They are not fitted pressures. The energy identity is

$$
\frac{dE}{dt}=-\frac{1}{\mu}\dot X^{\mathsf T}M\dot X\leq0.
$$

The mobility mu=0.05 sets an uncalibrated model clock. Explicit steps are
followed by a weighted Newton correction of **only the two volume constraints**.
Bounded backtracking reduces the actual step when quality or sufficient energy
decrease fails. The actual accepted intervals, rejected attempts, volume
corrections and iteration counts are retained. No correction imposes a cap,
plane, sphere or prescribed contact size.

## Fixed eight-path panel

Use gamma_m=1, gamma_cc=1.2 and V*=4*pi/3 per cell. Initialize from the
independent Young-cap radius a=0.8298265333662436. Each initial triangulated
pair is uniformly rescaled once to give both cells the exact target mesh
volume. The cap equations are not called by subsequent vertex dynamics.

Two initial preparations are fixed:

- **Control:** the undistorted, volume-normalized triangulated cap doublet.
- **Distorted:** stretch x by 1.08 and y by 1/1.08, preserving volume under
  the affine part; then displace the single shared interior interface vertex
  by +0.04 in world z and correct the two volumes. The resulting rim must have
  axis ratio at least 1.10 and interface plane-fit RMS at least 0.002*R0.
  These checks establish that both rotational symmetry and interface planarity
  are actually challenged after volume correction.

Use polar/azimuth meshes (6,24) and (9,36), with timestep ceilings 0.02 and
0.01. The two preparations, two meshes and two clocks give **eight paths**.
All stop at t=60, with common readouts every 0.5. R0=(3V*/(4*pi))^(1/3)=1.
These are numerical preparations, not independent developmental histories.
No additional tension settings, starts or duration extensions follow scoring.

Each step has at most 12 halvings; volume Newton iteration has at most ten
iterations and 12 correction halvings. Each path has at most 200,000 accepted
steps. A failed path stays failed. All accepted-step diagnostics are saved;
full coordinates are saved on the 121 common clocks, with topology and exact
initial/final states. Uninterrupted geometry between saved clocks is not
independently reconstructed by the audit.

## Observation map and prospective acceptance

Contact area comes directly from shared triangles. The continuum target is
computed independently from the fixed volume and tension ratio:

$$
\alpha=\frac{\gamma_{cc}}{2\gamma_m}=0.6,\quad
R_*^3=\frac{3V_*}{\pi(2+3\alpha-\alpha^3)},\quad
A_{12,*}=\pi R_*^2(1-\alpha^2),\quad
\theta_{e,*}=2\arccos\alpha.
$$

Direct rim angles are measured from adjacent triangle normals and reported
with their finite-mesh bias. A second geometric readout fits a sphere to each
cell's free-surface vertices without using the input tensions or reference
radius. The fitted outward normals at the rim give an external opening angle.
Those fits are measurements of saved shapes, never constraints or forces.
Their residuals must pass separate gates, so an unsuitable fit cannot silently
supply a successful angle. Interface planarity and rim roundness are measured
from their coordinates, not imposed.

Prospective gates, all fixed in the configuration, are:

- Relative volume error <=1e-10 and per-step energy increase <=1e-12 of initial
  energy. Triangle quality 4*sqrt(3)*A/sum(edge_length^2) must stay >=0.05.
  The projected absolute volume rate must stay <=1e-10 and the two-constraint
  Gram condition number <=1e8.
- Final area error <=8% on the coarse mesh and <=5% on the fine mesh. Fitted
  Young-angle error <=5 and <=3 degrees, respectively. Free-surface sphere-fit
  RMS/R0 <=0.02/0.01; interface plane-fit RMS/R0 <=0.005/0.003; rim axis ratio
  <=1.05/1.03.
- Terminal area-weighted RMS vertex speed divided by mu*gamma_m/R0 <=0.02.
  The energy span in the last ten time units, divided by initial energy, must
  be <=1e-4. These are finite-window relaxation gates, not proof of exact
  equilibrium or a complete stability analysis.
- At a common mesh, maximum contact-area discrepancy over all common clocks,
  divided by the Young target area, <=0.1%, and maximum rigidly aligned vertex
  RMS/R0 over those clocks <=0.001. The coarse/fine mean actual-step ratio
  must be >=1.5. If backtracking makes the actual clocks coincide, nominal
  clock-cap agreement does not count as timestep qualification.
- Finest-clock mesh-pair area discrepancy <=3% and fitted-angle discrepancy
  <=2 degrees. Report target errors at both resolutions; a two-mesh comparison
  does not establish formal convergence order.

An independent reader imports no project model code. It checks frozen pins,
saved geometry/volume/energy, force derivatives, the constrained velocity
identity and all comparison flags. At all common checkpoints it separately
checks triangle intersections, allowing only the actual shared simplex where
faces share vertex IDs. Geometric length and intersection-area tolerances are
1e-10*R0 and 1e-10*R0^2. Intersection coverage is the saved common clocks, not
every accepted interval. No additional reference trajectories are needed.

Freeze code, configuration and this pre-outcome design before the panel.
One source report and one independent audit close the pilot. Operational
failures, unsettled paths, insufficient mesh agreement or physical failures
are retained without changing the thresholds. Production mechanics, regulatory
kinetics and GPU code remain outside this test. Passing would support a
fixed-topology free-vertex reference; it would not qualify changing cell
neighbors, autonomous cell identity or developmental shape symmetry breaking.

## Result: reliable constrained motion, incomplete registered qualification

All **eight paths reached t=60**, without execution errors, in 191.01 seconds
with two CPU workers. The pre-freeze focused suite passed **134 tests**.
These are two preparations, two spatial meshes and two numerical clocks;
they are not eight biological replicates. No horizon, preparation, tension or
acceptance threshold was changed after observing the results.

All four full-window timestep comparisons pass. Maximum contact-area
discrepancy divided by the Young target is 7.16e-6, and maximum rigidly aligned
vertex RMS/R0 is 1.95e-4. Mean actual-step ratios are 1.873–1.991, so
backtracking did not collapse the two clocks into one. Both finest-clock mesh
comparisons pass: endpoint contact areas differ by about 1.71%, and fitted
angles by at most 0.529 degrees. Area error relative to the continuum target
decreases from at most 3.23% on the coarse mesh to 1.50% on the fine mesh;
the corresponding fitted-angle errors are at most 0.864 and 0.336 degrees.

Relative volume error is at most 3.34e-15. Upward energy changes are bounded
by 2.92e-16 of initial energy, consistent with roundoff. Minimum triangle
quality is 0.221, above the 0.05 guard. Across 36,752 accepted steps there
are 388 rejected attempts, all energy-decrease rejections in the distorted
fine-mesh, larger-step path, each resolved by one halving. The largest dynamic
vertex displacement from volume retraction is 3.59e-8*R0. The one-time initial
volume correction is larger and is reported separately in each case receipt.

The independent audit reproduces all source decisions and checks all **968
saved common-clock meshes**. No nonlocal triangle intersections are detected
at the registered tolerances. It independently verifies initial/final force
derivatives, weighted constrained velocities, volume/energy readouts and
timestep/mesh comparisons. Its integrity checks pass in 31.99 seconds on
four CPU workers; it runs no additional mechanical trajectories. This covers
stored checkpoints, not every unsaved intermediate mesh.

**Overall registered qualification remains failed.** Only the fine-mesh
control passes every per-path criterion at both timesteps:

| Preparation | Coarse mesh, both clocks | Fine mesh, both clocks |
| --- | --- | --- |
| Control | Late energy span fails | All per-path gates pass |
| Distorted | Late energy span and registered node-ratio gates fail | Registered node-ratio gate fails |

The coarse last-ten-unit energy spans are 1.2764e-4–1.3037e-4 of initial
energy, exceeding the 1e-4 gate. Fine spans are 4.7855e-5–5.0268e-5 and pass.
Terminal speed gates pass on every path, but that does not erase the separate
energy-span failure or prove exact equilibrium.

![Free-vertex doublet geometry, original gates and post hoc roundness diagnosis](images/vertex-doublet.png)

## Post hoc diagnosis: node density is not rim shape

The original rim statistic uses the covariance of the **vertex positions with
equal weight**. It is not invariant to placing more vertices along one part of
the same curve. Consequently its failure cannot be interpreted directly as
persistent physical ellipticity.

Independent reanalysis of the saved distorted endpoints demonstrates this
problem. The following are measurements at the smaller timestep, not new
simulations or replacement acceptance decisions:

| Rim measurement | Coarse mesh | Fine mesh |
| --- | ---: | ---: |
| Original equal-node covariance ratio | 1.080166 | 1.084120 |
| Exact polygon arc-length covariance ratio | 1.004906 | 1.002892 |
| Fitted-circle vertex radial maximum/minimum | 1.004205 | 1.002702 |
| Full polygon radial maximum/minimum, including chords | 1.015264 | 1.007710 |

The circle is fit only to the saved geometry; no reference tension or radius
is used. Vertex radial ranges omit the inward deviation of straight polygon
edges, so the full-polygon numbers are also reported. The initially imposed
elliptical vertex radial ratio is about 1.1664; the physical boundary becomes
nearly circular over the window despite the original statistic remaining high.

The diagnostic also inserts three points along an **existing straight edge of
the identical final fine polygon**. The original ratio changes from 1.08412
to 1.15824, whereas exact arc-length moments are invariant to within 1.78e-15.
This isolates sampling bias without changing the physical geometry.

For an edge from p to q with length ell, the line-integrated second moment is

$$
\int_{\mathrm{edge}}xx^{\mathsf T}\,ds
=\ell\left[\frac{pp^{\mathsf T}+qq^{\mathsf T}}{3}
+\frac{pq^{\mathsf T}+qp^{\mathsf T}}{6}\right].
$$

Summing these moments, dividing by total perimeter and subtracting the outer
product of the arc-length centroid gives the geometry-weighted covariance.
The independent diagnostic and the figure label this analysis **post hoc**.
Original flags, frozen code and thresholds remain unchanged. In particular,
these measurements do not retrospectively qualify the failed panel.

## Decision and archived evidence

The pilot establishes working unrestricted vertex forces, precise volume
control and reproducible finite-window deformation on this fixed bonded
topology. It also exposes a shape-readout defect and incomplete coarse-mesh
energy settling. Shape measurements must be invariant to mesh parameterization
before they are used as scientific outcome gates. A further acceptance decision
must address that defect and retain the separate energy-settling issue;
there is no automatic duration extension or promotion to multicell development.
No chemical feedback, division, changing neighbors or spontaneous axis was
tested here, and no wet-mechanics prediction has been validated.

All inputs, the immutable pre-outcome design, source snapshots, partial-result
support, arrays and independent readers are saved in
[the data4 study directory](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/free-vertex-doublet-v1).
The [source review](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/free-vertex-doublet-v1/analysis/review.json)
retains its failed qualification; the
[independent review](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/free-vertex-doublet-v1/analysis/independent_review.json)
separates audit integrity from scientific acceptance. The separate
[rim diagnostic](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/free-vertex-doublet-v1/analysis/rim_parameterization_diagnostic.json)
records the measurement issue. Compact study data occupy approximately 11 MB
before the final figure and report copies.
