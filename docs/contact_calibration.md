# Contact-force calibration at the candidate thin interface

This prospective study follows the [isolated-cell calibration](interface_calibration_assessment.md).
The narrower interface, epsilon=0.0425, restored a near-unit cell interior but
has not qualified cell contacts or full development. Here we test whether passive
doublets bind, separate, or interpenetrate, and whether longer isolated controls
pass the existing finite-window force screen. Neither the production model nor
the completed studies changes. These synthetic preparations are not independent
developmental histories.

## Energy, material coefficients and clock

For two cells the additional interaction energy is

$$
E_{12}=\int\left[\frac{r}{2}\phi_1^2\phi_2^2
                     -Aq(\phi_1)q(\phi_2)\right]dV,
\qquad q(\phi)=\phi^2(1-\phi)^2.
$$

The coefficient r penalizes overlap of cell interiors. The coefficient A lowers
energy where diffuse interface profiles overlap. It is an adhesion amplitude;
it is not a measured biological contact tension. Each cell retains the baseline
surface energy and occupancy-volume penalty, with K_V=12 and
h(phi)=phi^2(3-2phi). At epsilon=0.0425, set gamma=2 and whole-force mobility m=2:

$$
\partial_t\phi_i=-m\frac{\delta E}{\delta\phi_i},\qquad
\gamma\epsilon=m\epsilon=0.085,\qquad
\sigma=\gamma\epsilon\frac{\sqrt2}{6}=0.02003469213.
$$

This retains continuum planar surface energy and leading sharp-interface
kinetics. Pair energy per unit area also scales with interface width, so leaving
A and r unchanged does not retain the same interaction energy per unit area.
Doubling both is a leading planar-area scaling control, not an exact finite-cell
material equivalence. The native mechanics kernel remains unchanged; its
`Config.dt=m*physical_dt`, while a new wrapper advances the reported physical
clock by `physical_dt`. Save both clocks and phase carry.

## Registered panel and duration

| Branch | A | r | Purpose |
| --- | ---: | ---: | --- |
| Repulsion only | 0 | 3 | Test separation without attraction |
| Legacy amplitude | 4 | 3 | Test the old pair amplitudes at the thin width |
| Area scaled | 8 | 6 | Compensate the leading width scaling of both pair terms |
| Stronger adhesion | 32 | 3 | Test a stronger attractive well at fixed repulsion |

For each branch, prepare one tangent doublet and one with an actual measured
axial phi=0.5 gap of -0.25R, with R=0.2. Use grids 120 and 160 in
[-1.12,1.12]^3 and physical timesteps 0.001875 and 0.0009375. This gives 32
doublet paths. Four isolated controls use the same two grids and two clocks,
with A=4 and r=3, which have no neighbor contribution in those controls.

All **36 paths** run to physical t=3.0, with observations every 0.075. Assess the
predeclared late window t=2.7–3.0. Do not extend the window or change the force
threshold after seeing the outcome. Every initial cell has exact discrete
occupancy volume 4*pi*R^3/3 to relative error below 1e-9. Solve the actual
trilinearly sampled contour gap to absolute error below 1e-10. Disable division,
growth, chemistry, polarity and material feedback; no random draws are used.
Full ligand dynamics remains required in scientific chemical assays.

## Binding is not the same as intersecting contours

Before dynamic integration, save a one-dimensional rigid planar-profile energy
curve for every branch over gaps -0.2 to 0.4. With profile length
ell=epsilon/sqrt(2), the two prescribed profiles are

$$
\phi_1(x)=\frac{1}{1+e^{(x+d/2)/\ell}},\qquad
\phi_2(x)=\frac{1}{1+e^{-(x-d/2)/\ell}}.
$$

Integrate their pair energy per area and its derivative with respect to gap d.
Report a well depth relative to the separated limit E_pair=0 and to 2*sigma,
and distinguish a true interior minimum from a finite-range boundary minimum.
At d=0 the exact checks are

$$
\frac{E_{12}(0)}{\mathrm{area}}=
\frac{\epsilon}{\sqrt2}\left(\frac{r}{12}-\frac{A}{140}\right),
\qquad
\left.\frac{d(E_{12}/\mathrm{area})}{dd}\right|_{d=0}=-\frac{r}{12}.
$$

The attractive interface-overlap term is symmetric about zero gap; repulsion
can shift the well minimum to a positive gap. A bound pair therefore need not
have intersecting phi=0.5 surfaces. Conversely, a contour intersection alone
does not establish adhesion. These rigid planar curves explain the interaction
law; they do not predict a deformable three-dimensional equilibrium or represent
an experimental contact-angle calibration.

## Measurements and acceptance

Record volumes, centers and separation, actual contour gap, energy components,
shell overlap, occupancy overlap, phase>=0.5 overlap, interface crest, phase
peaks, per-cell inner-half-radius phase means, phase>=0.9 core sizes and
connectivity, and overlap between high-phase cores. Any core loss or extensive
interpenetration remains visible and cannot count as successful physical
adhesion simply because the numerical path passes.

Decompose the independent float64 energy-gradient RHS into surface-gradient,
surface-potential, volume, repulsion and adhesion terms. For each term report
its contribution to instantaneous volume and occupancy-centroid rates:

$$
\dot V_i=\int h'(\phi_i)\,m f_i\,dV,\qquad
\dot{\mathbf c}_i=\frac{1}{V_i}
\int(\mathbf x-\mathbf c_i)h'(\phi_i)\,m f_i\,dV.
$$

These are independent-RHS predictions at the sampled field, not exact native
finite-step displacements. Evaluate visible and carry-reconstructed fields
separately. Report each force norm, the sum and its agreement with the
independent complete RHS. This distinguishes surface relaxation, volume forces,
repulsion and attraction without attributing all motion to adhesion.

Numerical gates remain: finite fields, zero clipping, connected phase>=0.5
cores, volume error below 5%, equivalent radius at least four voxels, boundary
occupancy below 1e-8, and epsilon/dx>=2.25. Each same-branch, same-preparation,
same-grid clock pair must agree within 0.01 effective phase, 0.5% relative volume,
1% of R in centroid position and 0.01 in phase peak. Report fine-clock grid
comparisons of physical observables without interpolating fields or claiming
a convergence order. Neither contact persistence nor an equilibrium-screen
pass is a numerical acceptance requirement.

A candidate equilibrium requires less than 1% late drift in volume, peak,
separation and energy, and physical RHS maximum <=1e-4 throughout the complete
late window on both field representations, with resolved masks and connected
cores. This finite screen does not establish asymptotic equilibrium or a
biological contact law. Failure to settle, separation, and core loss remain
outcomes rather than reasons to discard cases.

Separated cells can also pass a small-force screen. Compare each doublet's
total energy with twice the isolated-control energy at the same grid, clock
and time, and report whether tangent and overlapping starts approach similar
separations and energies. A negative excess energy is evidence favoring a
finite pair over that isolated reference, not proof of a globally stable bound
state. Interpret its sign against clock/grid discrepancies, the late-force
screen and core integrity; do not classify binding from stationarity alone.

## Execution and next decision

Use two low-priority CPU workers with single-thread numerical libraries, hidden
GPUs and an 8 GiB memory limit. Run isolated and strong-adhesion engineering
probes before production. Pin code, tests, protocol, static curves and the
completed source-study records; verify previous pinned code before and after.
An independent saved-field audit follows automatically after the workers finish.

Data destination:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/contact-force-20261107`.

First decide whether the isolated state meets the longer force screen and
whether any interaction branch supports a stable, resolved pair without losing
individual interiors. A useful outcome would justify a separate mechanical
calibration against experimental observables. This panel alone cannot select a
production adhesion law or support new embryo-shape, identity or sorting claims.
