# Independent free-surface and contact tension: prospective CPU screen

This is a **new mechanical constitutive prototype**, following the completed
[contact-recovery assay](contact_recovery_assessment.md). It is not an extension
of that assay, an accepted replacement backend, or a developmental simulation.
The [configuration](surface_contact_tension_config.json) fixes the scope and
thresholds before production; numerical acceptance and physical outcomes are
recorded separately, including unresolved angles and failed stationarity.

## Question and experimental motivation

Can independently specified cell-medium and cell-cell interfacial costs produce
increased compaction without destroying distinct cell interiors? The old diffuse
overlap/attraction energy does not directly expose these two measurable tensions.
Increasing its adhesion amplitude is not equivalent to controlling contact tension.

[Firmin et al., Nature (2024)](https://www.nature.com/articles/s41586-024-07351-x)
report an approximately fourfold rise in free-surface tension during human
compaction, with contact tension approximately steady. That motivates the
direction of this screen. Our dimensionless coefficients, times and starting
shapes are not fitted to their measurements. Neither a universal 150-degree
target nor the existing polarity law's sign is assumed validated by the paper.

## Candidate energy and its interpretation

Use three fractions: $u_1,u_2$ for two cells and $u_m$ for the surrounding medium,
with $u_i\geq0$ and $u_1+u_2+u_m=1$. The medium is an energetic phase, not fluid
with pressure, viscosity, pumping or a lumen. This differs from the independent,
overlapping cell fields in the production model.

$$
E=\int_\Omega\sum_{i=1,2,m}k_i
\left[\frac{\epsilon^2}{2}|\nabla u_i|^2+u_i^2(1-u_i)^2\right]\,dV
+\sum_{i=1,2}\frac{K_V}{2V_*}(V_i-V_*)^2,
\qquad V_i=\int_\Omega h(u_i)\,dV,
\quad h(u)=u^2(3-2u).
$$

The positive $k_i$ weight each phase's interface energy. For an isolated binary
planar interface, the logistic profile gives

$$
S=\frac{\epsilon\sqrt2}{6},\qquad
\sigma_{ij}=(k_i+k_j)S.
$$

Choose $k_1=k_2=1.5$ and $k_m=2f-1.5$, with $f=1,2,4$. Then
$\sigma_{cc}=3S$ is fixed, while $\sigma_{cm}=2fS$ increases. All coefficients
remain positive. The pairwise formula is checked by discrete planar energy
quadrature and relaxation allowing the third phase; it is not assumed exact
at a curved junction with finite interface width.

$V_*$ is the volume of a sphere of radius 0.2, $\epsilon=0.0425$, $K_V=48$ and
mobility $m=2$. The stronger volume penalty limits compressibility across the
fourfold tension change. It is fixed across branches and is not the old default.
Volumes use smooth occupancy, preserving a zero volume-force derivative in
pure phases. At a binary interface the two occupancies sum to one, but at a
three-phase junction their sum need not equal one. This diffuse-junction
convention must not be interpreted as an exact partition of biological volume.

The step is the projected energy descent

$$
u^{n+1}=\Pi_{\mathcal S}\left(u^n-m\Delta t\,\frac{\delta E_h}{\delta u}\right),
\qquad \mathcal S=\{u_i\geq0,\ \sum_i u_i=1\}.
$$

Projection is part of the candidate dynamics, not hidden numerical clipping.
The constraint's reaction force is necessary: stationarity is measured with
the projected rate at a fixed diagnostic step $10^{-4}$, not the unconstrained
gradient and not force in newtons. Dynamics is not volume-conserving flow;
the penalty supplies finite compressibility. No time calibration to embryos
is claimed.

## Geometry, scope and controls

Use a finite-volume meridional grid with the full cylindrical weight
$dV=2\pi r\,dr\,dz$. This represents a three-dimensional **axisymmetric** doublet,
not a flat two-dimensional tissue. No-flux conditions apply at the axis and
outer boundaries. Off-axis instability, general cell networks and division
cannot be assessed with this surrogate.

The supplied tangent and already-contacting cap preparations have separately
matched discrete occupancy volumes and identical fields across tension branches.
The cap preparation uses geometric parameter 0.75 regardless of the tested
tensions. These are synthetic preparations, not imported embryo histories.

Three gains × two preparations × two spacings × two timesteps give **24 paths**,
12 timestep pairs and six fine-clock mesh comparisons. Spacings are 0.014 and
0.0105; timesteps are 0.0009375 and 0.00046875. These satisfy the conservative
explicit diffusion restriction at the largest tested coefficient. The domain is $0\leq r\leq0.63$,
$-0.84\leq z\leq0.84$. All paths stop at $t=30$, observed every 0.3, with full
fields saved over $t=27$–30. No chemistry, polarity, division or GPU is used.
No horizon extension or stronger-tension branch follows a failed screen.

## Checks and decision

Before production, test the energy gradient against finite differences, the
simplex projection against an independent constrained optimizer, geometric
angle estimation against known spherical caps, and planar surface costs.
Planar interfaces are relaxed for 1.5 units at step 0.0009375. Relative surface
energy error and third-phase contamination must each be below 1%. A failed
planar screen blocks the doublet panel. Code, tests, configuration and this
protocol are hash-pinned before the first production integration.

Path gates: finite values, simplex error <=1e-12, no phase below -1e-14,
occupancy-volume error <=5%, boundary occupancy <=1e-8, and sampled energy
increases <=1e-10. These are sampled checks every 0.3, not claims of continuous
boundary/energy monitoring. All timesteps enforce the simplex by construction.
Clock gates over every saved late-window field: max field difference <=0.01,
relative volume difference <=0.005, separation difference / R <=0.01. Both
resolved angles must agree within one degree; a mismatched resolved/unresolved
classification fails that geometry comparison. Both unresolved angles leave
angle qualification unavailable rather than confirming an angle.

Fine-clock mesh comparisons require separation / R agreement within 0.03 and,
when resolved, angle agreement within three degrees. These are two-grid
comparisons, not an inferred convergence order. No arbitrary interpolation of
fields is used to declare spatial convergence.

Read out separation, occupied volumes, energy, connected $u_i\geq0.9$ cores,
and the free-surface cap shape. Each cell must have one core containing at least
5% of its target volume, with zero high-core overlap. At the symmetry plane,
the medium's 0.5 contour locates the rim; a cap fit uses the cell's 0.5 contour
at least $2\epsilon$ away from that plane. Fewer than five samples, a rim under
two voxels, a negative cap centre or relative RMS fit error >2% is unresolved.
This estimator is independent of the supplied tension values.

For a symmetric sharp-interface cap doublet, force balance predicts

$$
\alpha=\frac{\sigma_{cc}}{2\sigma_{cm}}=\frac{0.75}{f},
\qquad \theta_e=2\arccos\alpha.
$$

Compare the measured geometric proxy with that sharp-interface prediction;
do not calculate the reported measured angle from the input coefficients.
Agreement within eight degrees is a **candidate finite-width calibration**,
not experimental validation. Report prediction residuals even if they fail.
Stationarity requires the projected rate <=1e-4 over the entire late window.
Common endpoint preparations require late-window max field difference <=0.02
and separation difference / R <=0.02. Compaction requires a gain-4 versus gain-1
angle increase of at least five degrees with reduced separation, agreeing in
both preparations and grids, intact cores, and numerical qualification.
Stationarity and sharp-interface agreement remain separate required checks
before any equilibrium calibration claim.

Saved-field remeasurement and unchanged source hashes are required before final
assessment. If this prototype supports the intended mechanics, the next gate
is a limited full-3D comparison and subsequent transport recalibration. There
is no automatic promotion into the production developmental model.
