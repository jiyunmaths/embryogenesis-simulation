# Force-driven deformation of a closed curved doublet

## Question and scope

The [four-cell tracking test](contact_tracking.md) qualified contact bookkeeping
under prescribed motion. This next check replaces prescribed shape with an
energy-driven shape coordinate. Can a volume-conserving pair of curved closed
cells relax to independent tension-balance targets, and provide consistent
contact area for passive exchange?

Use a **restricted spherical-cap family**, not a general moving mesh solver.
Each cell has a curved spherical exterior and a shared flat contact disk.
The disk radius is a mechanical variable. The free exterior is assumed to
remain spherical while the contact line moves; that reduction is imposed,
not derived from full cortex or fluid dynamics. Surrounding medium is the complement
of the closed cells; it is not a pressurized fluid model. Positive bonded
contact is an initial condition. Film drainage, contact nucleation, detachment,
non-axisymmetric rearrangements and division are not modeled.

The observable is contact radius/area and geometric compaction angle as a
function of time and interfacial tensions. The observation map is the actual
cap geometry, followed by g=P A for a passive tracer. Independent references
are constrained surface mechanics and another ODE implementation. This is
mechanical/numerical verification, not an unfitted embryo prediction; selected
coefficients and time units are not experimental measurements.

[Configuration](cap_doublet_config.json),
[mechanical utility](../embryo/contact_dynamics.py),
[existing benchmark runner](../benchmarks/contact_dynamics.py).

## Closed geometry, volume and surface energy

Let a be shared-disk radius and h the height of each cap above its contact
plane. Each cell's fixed volume is V=4*pi/3, equivalent to a unit sphere.

$$
V=\frac{\pi h}{6}(3a^2+h^2),\qquad
R=\frac{a^2+h^2}{2h},\qquad
A_{cc}=\pi a^2,\qquad A_{cm,\mathrm{total}}=2\pi(a^2+h^2).
$$

For every a, solve the volume equation for its unique positive h. The source
uses a closed hyperbolic expression; the reference solves the cubic directly.
The geometry remains closed and nonoverlapping: one cell lies above the contact
plane and the other below it. Constant volume is a constraint, rather than a
penalty that permits transient collapse.

With cell-medium tension gamma_m and shared-contact tension gamma_cc,

$$
E(a)=2\gamma_m\pi(a^2+h(a)^2)+\gamma_{cc}\pi a^2,
\qquad h'(a)=-\frac{2ah}{a^2+h^2},
$$

$$
E'(a)=2\pi a\left[\gamma_{cc}+2\gamma_m\frac{a^2-h^2}{a^2+h^2}\right],
\qquad \dot a=-\mu E'(a),\qquad \dot E=-\mu[E'(a)]^2.
$$

These are effective interfacial costs; they do not identify molecular adhesion
separately from cortical tension. Mobility mu=0.05 sets an arbitrary mechanical
clock. Motion follows the energy derivative within the cap family. It is not
a claim that independently moving mesh vertices obey these forces.

The independent equilibrium target is Young balance. With
alpha=gamma_cc/(2 gamma_m),

$$
R_*^3=\frac{3V}{\pi(2+3\alpha-\alpha^3)},\qquad
a_*=R_*\sqrt{1-\alpha^2},\qquad h_*=R_*(1+\alpha).
$$

The per-cell interior polar angle is beta=acos(-alpha), while the external
compaction angle is theta_e=2*acos(alpha)=2*(pi-beta). These conventions are
not interchangeable. The trajectory's angle is measured from its a/h geometry,
not obtained by substituting input tensions into the target formula.
At a=0 the deterministic radius equation is stationary; this test starts from
positive contact and makes no claim of spontaneous attachment.

## Fixed panel and passive transport

Keep gamma_cc=1.2 and use gamma_m=1 or 2, giving alpha=0.6 or 0.3. Start from
a=0.2 and a=1.1, bracketing both positive equilibria. Three RK4 timesteps
0.05, 0.025 and 0.0125 give **12 mechanical paths**, each stopping at t=60.
This horizon is selected from the slow baseline's approximate initial growth
rate 0.251 and local relaxation rate 0.563, before inspecting any paths.
Report every 0.25 and preserve all accepted internal states. No radius clipping,
forced equilibrium reset or duration extension is allowed.

Advance radius together with area exposure J and dissipated energy D:

$$
\dot J=\pi a^2,\quad \dot D=\mu[E'(a)]^2,\quad
J(0)=D(0)=0,\quad E(t)-E(0)+D(t)=0.
$$

The fixed-volume passive pair has P=0.05 and initial concentrations (1,0.2).
For equal volumes, its conserved mean is 0.6 and its contrast is

$$
c_1-c_2=0.8\exp[-2PJ/V],\qquad
c_{1,2}=0.6\mathbin{\pm}0.4\exp[-2PJ/V].
$$

A P=0 algebraic control leaves both concentrations unchanged. The area comes
from the energy-driven shape, not a prescribed loading-area law. Passive mixing
does not establish cell identity or instantiate the activator-inhibitor model.
No chemical or polarity feedback is included in this mechanical qualification.

The source runs Radau and BDF once per physical preparation/tension case:
**eight reference trajectories**, reused across numerical timesteps. The
independent audit may run **four DOP853 trajectories**, using cap height as its
state with the correctly transformed mobility. No additional parameter, initial
state, data, developmental-history or GPU panel is authorized by this design.

## Curved mesh readouts and prospective gates

Read out closed meshes at initial and final states of each finest-clock case:
eight doublet states, each at polar/azimuth counts (16,64) and (32,128).
Use a single apex, polar rings including the shared rim, and a disk center.
The two cells share the identical disk with opposite outward winding.
Meshes are readouts of the analytical cap family. Dynamics and tracer exposure
use its exact curved geometry and disk area, not approximate polygon areas.

Require positive finite stages, analytic volume error <=1e-12, sampled/internal
energy increases <=1e-12 of initial energy, and energy-dissipation balance error
<=1e-5 of initial energy. Endpoint force normalized by 2*pi*gamma_m*R0 must be
<=1e-8; geometric external angle error <=1e-6 radians and equilibrium contact
area relative error <=1e-6. This is mechanical stationarity of the radius;
cumulative area exposure keeps growing, and passive chemistry may still relax.
A nonstationary mechanical endpoint remains nonstationary.

Across each path, radius/reference error must be <=1e-5*R0, area exposure error
scaled by R0^2*T <=1e-6, tracer concentration error <=1e-7, and relative total
tracer amount error <=1e-12. Reference solvers must agree in radius within
1e-9 and scaled J/D within 1e-8. Errors must not increase with timestep
refinement, allowing 1e-12 roundoff slack. These are numerical effect budgets,
not biological uncertainty intervals.

Closed meshes require exact opposed edge incidence, positive signed volumes,
and consistent orientation. Curved surface/volume errors must be <=2% on the
coarse readout and <=0.5% on the fine readout, decreasing under refinement.
Report shared-disk polygon error separately. Closure and paired-interface
orientation use 1e-12 relative area tolerance. Neither this two-level mesh check
nor analytic-family forces qualify general 3D mesh mechanics.

Freeze this configuration and implementation before execution, then close with
one report and independent saved-data audit. Preserve failures without tuning
or replacing preparations. Force-driven curved deformation is the decision;
contact creation/loss and calibrated wet mechanics remain separate. No
production developmental model is replaced by this test. The doublet axis is
imposed by the preparation; no spontaneous axis or cell identity is claimed.

## Completed result and decision

**The restricted force-driven doublet passes.** All 12 candidate trajectories
and their prospective numerical gates pass, without clipping, retries, forced
equilibrium resets or changes to the registered panel. These are four physical
preparations at three timesteps, not 12 independent developmental histories.
The source panel, including its eight adaptive references, took 6.14 seconds
on one CPU worker. The focused model/workflow regression suite passed 103 tests.

Both weak and broad initial contacts relax to the same positive equilibrium
for a given tension ratio:

| Free-surface tension gamma_m | Contact tension gamma_cc | Final contact radius | Final contact area | External compaction angle |
| --- | --- | --- | --- | --- |
| 1 | 1.2 | 0.829827 | 2.163339 | 106.260 degrees |
| 2 | 1.2 | 1.065194 | 3.564573 | 145.085 degrees |

Doubling the free-surface tension at unchanged contact tension increases
equilibrium contact area by **64.77%**. These values agree with the independent
Young-balance target; they verify the implemented reduction, rather than
predict an experimental response excluded from fitting. The differing early
contact areas leave different passive tracer contrasts even after the
mechanical radii have converged.

![Closed curved doublets, force-driven contact relaxation and passive exchange](images/cap-doublet.png)

The independent saved-data audit passes for all **33,612 accepted internal
states** and all 16 initial/final doublet mesh readouts. It imports no project
model code and uses four DOP853 references in cap height, with the mobility
transformed from the radius coordinate. No additional candidate paths were run.
Across the entire timestep panel, its largest radius discrepancy is 3.438e-8,
scaled integrated-area discrepancy 2.820e-9, and tracer concentration discrepancy
1.141e-9. On the finest timestep those fall to 1.302e-10, 1.151e-11 and
4.499e-12, respectively. All registered refinement checks pass.

Analytic relative volume error is at most 1.78e-15 and the independently
recomputed relative tracer amount error is at most 1.77e-16. Energy increases
remain within roundoff; the largest relative energy-dissipation residual is
5.54e-9. All closed meshes have consistent orientation and an exactly shared,
oppositely wound interface. The fine readouts have at most 0.126% curved-area,
0.249% volume and 0.041% disk-area error, each smaller than on the coarse level.
These are approximation errors of the mesh readout; dynamics uses the exact
fixed-volume cap geometry.

The decision is to retain this as a small mechanical reference, while leaving
production developmental mechanics unchanged. The imposed cap family, initial
bond and symmetry axis still prevent a claim about general cell rearrangement,
contact nucleation, spontaneous shape symmetry breaking or cell identity.
Independent wet-mechanics calibration and a justified contact/medium law remain
open prerequisites to developmental integration.

The frozen design, code snapshots, full arrays, independent reader and receipts
are in [the data4 study directory](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/force-driven-cap-doublet-v1).
The main saved checks are [the source review](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/force-driven-cap-doublet-v1/analysis/review.json)
and [the independent review](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/force-driven-cap-doublet-v1/analysis/independent_review.json).
The immutable pre-outcome design is `source/registered_design.md` there; this
report adds the outcome without changing that registered snapshot.
