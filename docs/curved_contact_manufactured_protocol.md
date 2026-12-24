# Manufactured curved contact and finite-pool exchange: prospective protocol

This is a **manufactured, prescribed-motion test**, not a simulation of
force-driven rearrangement. It checks whether curved, closed cell surfaces,
contact events and conservative chemical exchange can be represented together
against an analytic reference. Its outcome cannot qualify free multicell
mechanics, contact nucleation under forces, extracellular diffusion, cell
division or development. The geometry, clocks, controls and numerical limits
below are fixed before examining this panel's results. Failed or unresolved
cases remain in the report.

## Geometry and independent reference

Use four equal-volume cells, each of target volume $V=4\pi/3$, in two widely
separated pairs, 0–1 and 2–3. Each pair has centers on a line. Within each
pair, truncate equal spheres at their common perpendicular bisector when they
overlap and retain the outward spherical surfaces and one common circular
interface. Different pairs are positioned far enough apart that their surfaces
cannot intersect during the test. Cell motion and shape are prescribed; there
is no mechanical solver.

For pair 0–1 use

$$d_{01}(t)=2-0.2\cos(2\pi t),\qquad 0\le t\le1.$$

Pair 2–3 has fixed separation $d_{23}=1.8$. At every distance $d<2$, choose
the sphere radius $R$ independently from the positive solution of

$$\frac{\pi}{3}\left(2R^3+3R^2\frac d2-\left(\frac d2\right)^3\right)=\frac{4\pi}{3}.$$

For $d\ge2$, set $R=1$. The independent continuous contact and free areas per
cell are respectively

$$A_c=\begin{cases}\pi(R^2-d^2/4)&d<2,\\0&d\ge2,\end{cases}\qquad
A_f=\begin{cases}2\pi R^2+\pi Rd&d<2,\\4\pi&d\ge2.\end{cases}$$

The first pair loses contact at $t=0.25$ and reforms it at $t=0.75$; in
between it has a positive gap $d-2$. At the exact tangencies, classify the
topological contact as **unresolved**, with the limiting area zero used only
for quadrature. Do not use a numerical area threshold to claim a contact event.
The fixed pair remains in contact throughout. Other cell-cell interfaces are
absent. Compute the radius via a bracketed scalar root solve, and independently
check its target-volume residual to $10^{-12}$ relative. The analytic formulas
above, not the numerical mesh output, are the reference.

## Meshes, clocks and observation

These limits are specified before the dynamic panel and its outcomes, but are
not blind to geometry: the fixture developer has already inspected static mesh
errors at separations 1.4 and 2.3. A separate implementation review also ran
all four finest-mesh/fine-clock transport arms against their references before
the full panel. These preflight checks are not independent validation, and the
thresholds below were not changed after their inspection.

Construct closed, consistently oriented triangulated sphere caps and shared
interface disks at subdivisions 12, 24 and 48, using respectively 24, 48 and
96 equal azimuthal segments and 12, 24 and 48 intervals along each spherical
arc. In contact, both cells must use the
same rim vertices and interface triangles, with opposite orientations. In a
gap, the two closed sphere meshes must have disjoint vertices and no shared
triangles. Refine consistently across levels; save the mesh construction
rules and all evaluated times. A zero-area tangency is a limit, not a
degenerate triangulated disk.

Use independent chemical maximum steps $1/32$, $1/64$ and $1/128$ for each
mesh level: **9 moving-geometry cases**. Observe at multiples of $1/16$ and at
both events, with all accepted chemical substeps and face areas retained. Event
times are boundaries of integration: no substep or area interpolant may span a
contact-loss or formation event. In addition, test a shifted schedule whose
unsplit intervals would cross both events; the implementation must insert the
event boundaries or reject the intervals. Splitting must not be inferred from
a small area cutoff.

Construct and inspect explicit meshes at $t=0,0.125,0.249,0.251,0.375,0.5,
0.625,0.749,0.751,0.875,1$ for each subdivision. Measure cell volume from
their triangles, and compare with $V$ rather than asserting exact mesh-volume
conservation. Relative cell-volume errors must be
at most 0.08, 0.025 and 0.008 for meshes 12, 24 and 48. At the common
observations and chemical evaluation times, maximum absolute errors in each
contact area, normalized by $1^2$, must be at most 0.04, 0.012 and 0.0035;
for each free area at those explicit mesh times, normalized by $1^2$, at most
1.2, 0.35 and 0.10. The
maximum error at each refinement must be no more than 0.65 times its coarser
counterpart, except when the latter is below $10^{-12}$. These are mesh
accuracy requirements, not empirical fits. Every reported non-tangency mesh
must have closed oriented cell surfaces, positive triangle areas, correct
interface ownership, and no intersections other than declared shared
interfaces and their boundaries. These explicit meshes and intersection checks
are confined to the 11 sample times: the test does not reconstruct or check
physical mesh topology at every chemical midpoint, nor establish continuous
collision safety. At chemical evaluation times use the independent exact
regular-polygon contact area: for $N$ azimuthal segments and contact radius
$r_c$, $A_{c,N}=\tfrac12 N r_c^2\sin(2\pi/N)$; use zero in the gap and the
zero limit at tangency. Compare that area with the circular reference at the
common observations and chemical evaluation times.

## Transport and matched controls

Add a finite, well-mixed medium pool of fixed capacity $V_m=16V$. This is an
explicit chemical compartment but **not a spatially resolved extracellular
volume**. In this manufactured fixed-volume geometry the transport denominators
are the analytic fixed cell volumes $V$ and pool volume $V_m$; measured mesh
volumes are independently audited above, not silently substituted or claimed
exact. Initial concentrations are $(1,0.1,0.4,0.2)$ for cells 0–3 and 0.2
for medium. No reaction, source or sink is present. For either contacting cell
pair use $g_{ij}=P_c A_{ij}$, $P_c=0.2$, with the exact regular-polygon
interface area at chemical midpoints. For each cell–medium connection use
$g_{im}=P_m A_{f,i}$, $P_m=0.025$, with the analytic free area above. Other
cell-cell conductances are zero. This hybrid deliberately isolates discretized
direct-contact area; it does not claim mesh-consistent capacities or an
independent reconstruction of the medium interface.
Evolve **amounts** $m_i$ by pairwise flux $g_{ij}(m_j/V_j-m_i/V_i)$ and
record signed transfers per pair. During the open 0–1 gap its direct
conductance and transfer must be exactly zero; exchange through the medium is
recorded separately and can be nonzero.

For each mesh and clock, run the following matched cases with the same initial
amounts, giving **36 cases total**:

1. Moving geometry and finite medium, as above.
2. Moving geometry, impermeable medium ($P_m=0$).
3. Moving geometry and finite medium, but hold only the 0–1 chemical contact
   conductance at its initial value. This is a deliberately nonphysical
   fixed-contact control, so direct flux in the gap is allowed and must not be
   mistaken for a correct gap result.
4. No-event geometry: fix both pair distances at 1.8 with the finite medium.

Additionally run a uniform-concentration equilibrium check for the moving
geometry, and a zero-permeability check; these are controls, not independent
biological replicates. Report completed denominators for all cases and
controls. The reference trajectory uses analytic areas and the corresponding
control's permeability and fixed-contact rules, and an independently
implemented high-accuracy ODE integrator, split at the exact
events, with relative tolerance $10^{-11}$ and absolute tolerance $10^{-13}$.
Repeat it at tenfold tighter tolerances and require maximum concentration
agreement $\le10^{-9}$. A separate exact-geometry clock series isolates
chemical time error from mesh-area error.

## Predeclared transport and event gates

For **every** case require nonnegative amounts to absolute tolerance
$10^{-13}$, total amount drift $\le10^{-12}$ relative to the initial total,
and reconstructed pair-transfer balance for each compartment $\le10^{-11}$
in amount units. Require the exact-zero gap rule in cases 1 and 2, and the
equilibrium and zero-permeability controls to stay constant within $10^{-12}$
in concentration. The no-event case must have no reported 0–1 loss or gain.
For the moving case, loss and formation must be bracketed within one
pre-split step, with bracket width at most the corresponding clock; a claimed
positive gap needs a strictly positive computed separation, not a display
threshold.

For all 36 cases, the maximum absolute cell or medium concentration error at
common observations against the analytic-geometry reference must be at most
0.005, 0.002 and 0.001 at mesh levels 12, 24 and 48, respectively. On the
finest mesh, successive clock differences in concentrations must be at most
0.001 (32 versus 64) and 0.0005 (64 versus 128); finer differences must not
exceed coarser differences plus $10^{-10}$. The separately computed
exact-geometry clock series must have the same decreasing-difference property
and a finest-clock error $\le0.0005$. Compare the 0–1 transfer accumulated
separately over each of the three event-separated intervals with the independent
reference: maximum absolute discrepancy $\le0.002$ amount units for the
finest mesh and clock. The shifted-clock test must satisfy the same
conservation, direct-gap and event-splitting rules.

Classify the panel as passed only if every required case and control completes
and every applicable gate passes. Otherwise report failures and unresolved
topology explicitly. A pass establishes only this prescribed-geometry and
transport benchmark; force-based motion, physical surface reconnection,
loading work and remeshing across true mechanical topology changes still need
separate tests.
