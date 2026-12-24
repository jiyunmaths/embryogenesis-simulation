# Isolated-cell interface-thickness calibration

The [mechanical calibration](mechanical_calibration_assessment.md) showed low
phase peaks in isolated small cells even after spatial refinement. This
prospective, bounded study asks whether a thinner interface restores a near-unit
interior while retaining the intended interfacial energy and leading interface
kinetics. It does not fit adhesion, change the active GPU study, or add biological
mechanisms. These preparations are numerical calibration cases, not histories.

## Controlled energy and physical time

For one cell the baseline energy is

$$
E=\int \gamma\left[q(\phi)+\frac{\epsilon^2}{2}|\nabla\phi|^2\right]dV
  +\frac{K_V}{2V_*}(V-V_*)^2,
\qquad V=\int h(\phi)dV.
$$

Here h(phi)=phi^2(3-2phi), q(phi)=phi^2(1-phi)^2, epsilon is interface width,
gamma is the coefficient of the interfacial energy, V_* is the target occupancy
volume, and K_V=12 controls the penalty for volume deviation. There are no
neighbour interactions in a single-cell preparation.

The continuum planar interface cost per unit area is

$$
\sigma=\gamma\epsilon I,\qquad I=\int_0^1\sqrt{2q(s)}\,ds=\frac{\sqrt2}{6}.
$$

Choose epsilon_0=0.085 and gamma_0=1. For each width set

$$
\gamma=\gamma_0\frac{\epsilon_0}{\epsilon},\qquad
m=\frac{\epsilon_0}{\epsilon},\qquad
\partial_t\phi=-m\frac{\delta E}{\delta\phi}.
$$

Holding gamma*epsilon fixed preserves continuum planar surface energy. Scaling
the **whole** energy gradient by mobility m preserves stationary force balance.
It also keeps m*epsilon fixed: in the leading sharp-interface approximation,
normal velocity is proportional to m*epsilon times capillary and volume pressure.
This controls leading interface kinetics while allowing the finite-width profile
itself to change. It does not guarantee identical finite-width transients or
identical discrete surface energies.

The existing native mechanical kernel remains unchanged. Its update coefficient
is `Config.dt = m * physical_dt`; a new additive advance wrapper increments
reported time by `physical_dt`. Both timesteps and the mobility are saved.
Force diagnostics report the native energy gradient f and the physical RHS m*f.
The candidate-equilibrium screen uses physical RHS norms on both visible and
carry-reconstructed fields, not a width-dependent native-gradient cutoff.
The optional m*gamma*t diagnostic is the bulk reaction clock; it does not replace
the matched physical interface time t.

## Registered panel

| Panel | Radius R | Width epsilon | Grid | Physical timestep |
| --- | --- | --- | --- | --- |
| Main small cells | 0.2 | 0.085, 0.06375, 0.0425 | 120, 160 | 0.001875, 0.0009375 |
| Large-cell reference | 0.4 | 0.085 | 120, 160 | Both |
| Matched-spacing domain controls | 0.2 | 0.085 | 60, 80 | Both |

This gives **20 new paths**, all in [-1.12,1.12]^3. Run to physical time 1.5
with observations every 0.075 and no automatic extension. The smallest
epsilon/dx is 2.277 on grid 120 and 3.036 on grid 160. These are resolution
controls, not a claim that the thinnest interface is already spatially converged.

For domain controls, reuse the completed wide-box baseline at extent 2.24 and
grids 120/160, which match the new grid-60/80 spacings. Compare their exact
central-half lattice crops without interpolation, accepting only floating-point
coordinate roundoff. Pin the original protocol, saved audit and all relevant
input/output files before launch. Compare whole-cell volumes and centroids as
well as cropped fields, and report wide-domain occupancy outside the crop.

Every cell starts at the exact discrete occupancy volume 4*pi*R^3/3, solved for
its own width and grid. Save the initial profile, contour radius, phase carry,
target, energy and coefficient controls. Disable chemistry, division, growth,
polarity and material feedback. Retain full ligand dynamics for scientific
chemical assays; this test has no chemical update.

## Measurements and numerical gates

Save initial/final phase and carry, complete sampled histories, volume, phase
peak, inner-half-radius mean phase, phase>=0.9 core volume, contour geometry,
energy terms, continuum target surface energy and measured discrete planar
profile energy. Save both native-gradient and physical-RHS norms and their
visible/effective representation differences.

Use the previous numerical limits: no clipping, finite fields, connected
phase>=0.5 core, volume error below 5%, radius at least four voxels, and boundary
occupancy below 1e-8. Require initial volume error below 1e-9, correct coefficient
and clock relationships within 1e-12 relative error, and epsilon/dx>=2.25.
For each physical setup, paired timesteps must agree within 0.01 effective phase,
0.5% relative volume and 1% of R in centroid position. Widths are never treated
as timestep pairs.

The matched-spacing domain comparisons use those same field, volume and centroid
limits plus a 0.01 phase-peak limit. Main-grid comparisons report physical
observables without interpolating fields or claiming a convergence order.
Keep numerical failures, residual motion and unresolved observables visible.

Candidate equilibrium requires less than 1% late drift over t=1.2–1.5 and
physical RHS maximum below 1e-4 on both representations. It is only a finite
screen, not proof of an attractor. A high phase peak is a geometric measurement,
not evidence of a cell identity or biological viability.

For the chosen mobility, the explicit diffusion factor is
dt_physical*m*gamma*epsilon^2/dx^2=dt_physical*epsilon_0^2/dx^2. Its largest
declared value is 0.0691, below 1/6. This preliminary check does not replace
the nonlinear numerical gates.

## Execution and next decision

Use two low-priority CPU workers, one thread per numerical library, hidden GPUs
and an 8 GiB memory cap. Run engineering probes before production and verify
the existing GPU study's pinned files before and after. Store all data under
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/interface-thickness-20261107`.

First assess whether the interior deficit decreases when epsilon/R decreases,
whether the result persists under grid and timestep checks, and whether the
domain controls pass. Do not select a production width from this finite test
alone. Contact-force/adhesion calibration follows a separate decision once the
single-cell representation is understood.
