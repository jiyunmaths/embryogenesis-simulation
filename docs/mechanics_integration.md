# From free three-dimensional mechanics to a coupled developmental model

This document connects numerical mechanics qualification to the longer-term
questions about changing contacts, signaling and cell identity. A numerical
pass permits the next engineering step; it does not establish biological
identity or experimentally validated embryogenesis.
Old failed studies remain failed. A new implementation must change the method
or answer a distinct physical question rather than relabel an old failure.

## Current result and its limits

Three new numerical gates pass their independent saved-data audits:

| Component | Accepted result | Scope still missing |
| --- | --- | --- |
| Free-coordinate 3D doublet | Distorted free surfaces, shared interface and rim recover; volume, dissipation, mesh and timestep checks pass | Contact creation/separation, multicell topology changes and division |
| Force-driven contact/transport bridge | Contact loss and reformation, resolved medium gaps and conservative exchange pass | Curved multicell interfaces, a free tissue envelope and calibrated loading |
| Full spatial ligand replay | Moving contacts change chemical profiles beyond solver/input errors; established opposing profiles survive this window | Bidirectional chemical feedback, polarity, autonomous identity and inheritance |

There are **no new developmental histories or experimental datasets** in these
tests. The six doublet paths, three contact paths and 32 chemical integrations
are numerical variants/preparations, not independent embryos. The experimental
prediction remains blocked by missing sample-linked loading metadata.

![Free-vertex recovery and a separate changing-contact transport test](images/mechanics-integration.png)

All new artifacts reside under
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/`.
The immutable folders are `free-vertex-mechanics-qualification-v1` (failed),
`free-vertex-mechanics-qualification-budgeted-v2` (passed),
`force-driven-contact-transport-v1` (restricted bridge, passed) and
`spatial-ligand-contact-replay-v1` (one-way replay, passed).

## Free three-dimensional doublet: qualification design

The original cap reduction has one mechanical coordinate. Here **every surface
vertex, the shared interface and the contact rim have three moving
coordinates**. The original surface-energy law and areal friction remain:

$$
E=\gamma_m(A_{1m}+A_{2m})+\gamma_{cc}A_{12},\qquad
V_1=V_2=4\pi/3.
$$

Use gamma_m=1, gamma_cc=1.2 and mobility mu=0.05. Volume-constrained gradient
descent satisfies the continuous identity dE/dt=-sum_i(m_i |v_i|^2)/mu.
Only the two volume constraints are retracted after a trial step. Bounded
backtracking preserves mesh quality and sufficient energy decrease. There is
no cap, sphere, plane, contact-angle or axial-symmetry projection during
motion. The initially bonded topology remains fixed in this first stage.

Start at contact radius **0.8 times the continuum Young radius**,
a0=0.6638612266929949, then apply the determinant-one x/y stretch 1.08 and
1/1.08 and displace the shared interior interface vertex by +0.04 R0 in z.
Correct only the two volumes. This challenges contact size, rim symmetry and
interface planarity. The old pilot began at the continuum Young radius, whose
area error can increase under finite-mesh relaxation even when motion is
correct. An undersized contact makes recovery toward tension balance a real
test. Two explicitly exploratory coarse runs establishing this distinction are
retained; they are not accepted qualification paths or biological histories.

Use three spatial meshes, polar/azimuth (6,24), (9,36) and (12,48), each with
two timestep ceilings: (0.01,0.005), (0.01,0.005) and (0.005,0.0025),
respectively. Run **six paths to a prospective fixed time 180**, saving
coordinates every 1 and every accepted/rejected step diagnostic. Assess
settling and dissipation over t=170–180. This new, longer recovery test does
not change the original t=60 pilot's failed qualification. Maximum accepted
steps per path are 200,000; no path is silently extended or replaced.

The optional compiled CPU implementation replaces only triangle arithmetic.
The original constrained velocity, friction, Newton correction and time
integrator remain unchanged. It uses no fast-math or parallel gradient scatter.
Pin the compiled module and its exact NumPy sibling. Compare forces, gradients,
volumes, mass weights, quality, short trajectories and finite differences
before using it. Preserve unsuccessful optimization attempts as well as the
selected implementation. Throughput evidence is separate from model evidence.

The complete prospective gates are in the configuration. They include:

- Relative volume error <=1e-10, upward step energy <=1e-12 of initial energy,
  minimum triangle quality >=0.05, minimum area/R0^2 >=1e-10, minimum edge/R0
  >=1e-8, projected absolute volume rate <=1e-10 and Gram condition <=1e8.
- Final area errors <=8%, 5%, 3.5%; Young-angle errors <=5, 3, 2 degrees;
  area-weighted sphere-fit RMS/R0 <=0.02, 0.01, 0.007; area-weighted interface
  plane RMS/R0 <=0.005, 0.003, 0.002; and arc-length rim moment ratios <=1.05,
  1.03, 1.02 on the respective meshes. Circle/plane/sphere fits are observations,
  never mechanical constraints. Sphere observations use positive degree-two
  triangle quadrature; interface moments are exact for the represented facets.
- Initial rim ratio >=1.10 and interface-plane RMS/R0 >=0.002. Area error,
  Young-angle error, rim anisotropy and plane residual must decrease from
  their initial values. All three material subsets must move by >1e-6 R0.
- Terminal RMS velocity divided by mu*gamma_m/R0 <=0.02; last-ten-unit energy
  span / initial energy <=1e-4; whole-window and late accepted-clock
  dissipation-budget defects <=5%; late sampled-versus-accepted integral
  discrepancy <=5%. Positive late loss and dissipation must exceed 1e-12 E0.
- At each mesh, paired late energy loss and dissipation differences <=1%;
  maximum common-clock area discrepancy / Young target <=0.001; aligned
  vertex RMS/R0 <=0.001; mean actual-step ratio >=1.5.
- Between adjacent meshes at their finer clocks, endpoint area discrepancy /
  Young target <=3% and fitted-angle discrepancy <=2 degrees. Area/angle
  target errors and sphere residual must decrease with refinement. This
  empirical check does not establish a formal convergence order.

Use physical arc-length rim observations, including the identical-polygon
edge-subdivision test. Do not use equal-node covariance as roundness. Require
finite data, exact saved endpoints, accepted-clock/energy continuity, no
clipping, and no topology or prescribed-shape operations. An independent reader
recomputes literal forces, constrained velocities, geometry and all decisions,
and checks **all 1,086 saved mesh-time records** for nonlocal intersections at
length/area tolerances 1e-10 R0 and 1e-10 R0^2. This covers saved clocks,
not every unsaved intermediate state. It integrates no extra trajectories.

Passing qualifies free 3D motion on this distorted bonded-doublet test across
the stated meshes/clocks. It does not qualify contact creation, separation,
wetting films, division, a free multicell tissue envelope or experimental
calibration. Those require subsequent tests with explicit contact topology.

## Mechanically changing contacts and transport

Use a small four-cell-plus-medium preparation to test the chain
forces -> geometry -> actual shared areas -> conductances -> chemical amounts.
The medium must be an explicit geometric compartment. A direct cell-cell
conductance g_ij=P A_ij exists only for a true shared face. A positive medium
gap has zero direct conductance; indirect transport through other cells must
not be mistaken for flux directly across that gap.

A volume-constrained three-dimensional power partition is being developed as
a **restricted contact/transport bridge**. Its seed coordinates move under a
declared surface-area plus loading energy, and its closed planar faces are
reconstructed rather than assigned. Planarity, convexity and the confining box
are imposed. This can test force-driven contact loss/reformation and conservative
exchange; it cannot substitute for independently moving curved multicell
interfaces or local Young balance at every junction. That distinction stays
explicit even if the engineering tests pass.

Require independent polyhedral areas/volumes, force derivative checks, actual
contact loss and reformation, positive separating medium, conservative amounts,
positive concentrations, energy descent, distinct timestep paths and
concentration/event-time refinement. Separate error in chemical integration on
a saved geometry path from error in the coupled geometry path itself. Full
ligand dynamics must remain in any later biological-signaling comparison;
an impermeable passive-tracer medium is only a declared transport control.

The first restricted bridge panel uses the declared noncoplanar four-cell and
one-medium sites, box [-1,1]^3, cell-cell tension 0.6, cell-medium tension 1,
wall tension 0.2 and tether stiffnesses (1,1,1,1,12). Only the medium's anchor
differs from its initial site. These fixed springs supply a declared mechanical
loading preparation; their energy is included, and contact changes are not
called spontaneous developmental organization. Laguerre weights enforce the
initial compartment volumes. Mechanical forces are central differences of
this constrained energy, epsilon=2e-5, independently checked at 1e-5.

Run three numerical clocks, dt ceilings 0.0125, 0.00625 and 0.003125, to
t=0.2 with common observations every 0.025, retaining **every accepted
endpoint**. Follow a direct-contact passive tracer (P=0.2, impermeable medium),
a finite-medium transit tracer (P_cell-medium=0.2), and a zero-permeability
control on the same geometry. No new mechanical paths are needed for these
transport controls. Capacities are the fixed geometric compartment volumes.
The declared transport forcing is the linear interpolation of accepted endpoint
face areas, advanced by a midpoint matrix exponential. Save integrated signed
pair transfers so indirect paths cannot masquerade as direct gap flux.

Engineering gates are fixed before running: volume error <=2e-10 relative;
partition volume error <=1e-10; reciprocal area error / box-side^2 <=1e-9;
independent area error / box-side^2 <=1e-8; amount conservation <=1e-12
relative; nonnegative amounts to absolute tolerance 1e-13; force-vector
discrepancy <=1e-5 relative; and finest-clock energy/dissipation trapezoid
defect <=2%. Between the two finer clocks require site error / box-side
<=0.01, area error / maximum face area <=0.03, concentration error <=0.005,
and corresponding contact-event bracket gaps <=0.00625. Errors must decrease
under refinement to slack 1e-9. Exact polygon geometry has no curved-mesh
refinement claim. The full configuration is
[here](power_partition_config.json).

An independent reader uses a different polyhedral construction, constrained
force differences and Radau amount integration. It separately checks
frozen-midpoint exchange and the declared varying-area forcing. Require
contact loss and reformation for pair (1,3), independently resolved positive
gap >1e-5 with a positive-length segment inside the medium, zero direct pair
conductance/transfer on resolved gap intervals, and the contrasting finite
medium transit. A geometry/area uncertainty remains unresolved, rather than
being repaired with a fitted contact cutoff. The fixed three-clock panel and
audit are not experimental replicates or a calibration dataset.

## Experimental prediction and later integration

The original experimental prediction still needs one fully mapped WT pull:
sample ID, failed/successful pressure bounds with frames, measured pipette
radius/ROI and authoritative image calibration, followed by a genuinely
reserved loading protocol. Existing midpoint forces cannot be inverted and
then counted as independent forcing. The request packet is ready locally;
no external message is authorized or sent. The metadata availability audit is
retained with this work. A new numerical model cannot reconstruct missing
experimental provenance.

After the applicable mechanics/contact gates pass, reconnect full ligand
dynamics with matched feedback, polarity and fixed-contact controls. Ask
separately whether changing contacts alters initiation and maintenance. Keep
any reduced-geometry conclusions separate from the original free-tissue model.
Then use an opposing cue followed by withdrawal during motion/division,
crossing inherited chemical state with the surroundings. For 16->32 daughter
retention, include transferred-state and transferred-context controls; sisters
in the same environment are not independent histories or proof of autonomous
inheritance. Fresh zygote cohorts follow those gates, with history as the
replicate. Larger cohorts and cavity-driven axes follow, rather than being
claimed from these numerical doublets.

## Energy-accounting controller: a method repair, with unchanged gates

The first six-path panel completes in 173.81 seconds. All shape recovery,
volume, settling, late-window and paired mesh/timestep checks pass, but the
finest dt=0.005 path fails its **whole-run** budget: loss L=0.21705183 versus
integrated dissipation Q=0.25382172, a 14.4865% discrepancy. Its dt=0.0025
partner has a 0.02362% defect. The independent first-attempt audit reproduces
this failure and finds no intersections at the 1,086 saved mesh-time records.
The error accumulates mainly over t=10–120, not merely the initial transient.
One accepted step predicts 1.13180e-4 dissipative work while losing only
1.27577e-7 energy: the weak Armijo decrease rule alone is insufficient.

Keep this failed panel and every gate unchanged. A new prospective version
adds **local energy accounting to time-step acceptance**, without changing
forces, area weights, volumes, initial preparation, horizon or observations.
For a trial already accepted by the original physical guards, define
L_k=E_before-E_after and Q_k=h_k D_before. Require

$$
|L_k-Q_k|\leq0.01\max(|L_k|,|Q_k|)
  +128\,\epsilon_{\rm machine}\max(1,|E_{\rm before}|).
$$

If it fails, reject the trial and halve its **actual** timestep. Keep every
rejected attempt, reason and diagnostic. Allow at most 12 such halvings and
propagate exhaustion; never clip coordinates or retry a failed physical guard
outside its original budget. The roundoff term prevents meaningless refinement
when the energy change is below floating-point resolution. It does not replace
the whole-run or late qualification gates.

The version-two panel repeats the same six preparations/clocks with this
controller and the exact same scientific gates. The original panel remains
failed even if the new method passes. This is numerical method development,
not extra independent physical or biological evidence. The corrected method
must still pass the independent force, geometry, energy, timestep, spatial and
saved-mesh embedding checks before it is qualified.

## Full spatial ligand on qualified contact paths: next registered question

The contact bridge permits a first **one-way geometry-to-chemistry** test.
Retain each of four cells' published De Mot G/N/receptor/ERK equations, and
five evolving ligand amounts, including the explicit medium. For capacities
C_i and concentrations F_i=m_i/C_i:

$$
\dot m_i=C_i p(N_i)-k_i m_i
 +\sum_j P A_{ij}(F_j-F_i),\qquad
p(N)=b+v_{sf}\frac{N^z}{K_{af}^z+N^z}.
$$

The medium has no secretion. Use the previously archived author's intracellular
and secretion/loss coefficients unchanged; no parameter or marker-data fit is
performed. This combines published intracellular kinetics with a **new declared
spatial communication model**, rather than claiming to reproduce the author's
mean-pool coupling. Ligand is never replaced by a mean pool or steady-state
formula, and receptor activation does not silently consume ligand.

Set effective capacities to the five initial geometric volumes divided by
the mean of the four cell volumes. This is a declared cell-associated signal
capacity assumption, not literal cytoplasmic FGF diffusion or measured
extracellular volume. It also holds production per capacity fixed, so unequal
capacities imply unequal absolute secretion. The source-free medium degrades
ligand at the same declared loss rate. Track total secretion and loss as two
additional integral coordinates; they are not chemical modes.

Use chemical time tau=0–100, mechanical time t=0.002 tau, and P=0.2 **per
chemical time unit**. Both the clock ratio and this permeability are unfitted
engineering choices. The numerical value 0.2 is not a calibration transferred
from the passive tracer's mechanical clock; matching that physical permeability
under this clock change would instead require P_tau=0.0004.

Compare four contexts: fixed initial contact areas; moving areas from the
intermediate contact path; moving areas from its finer path; and the finer
path with cell-medium permeability set to zero. Interpolate accepted endpoint
areas linearly in mechanical time, as declared in the transport qualification.
Cells in the blocked-medium control still exchange through their cell-cell
faces; the medium evolves as a disconnected decaying pool.

Use two chemical preparations on the identical geometry. Formation starts all
four cells at G=N=0, R=2.8, E=0.25 and all five signals at 0.066. Maintenance
transplants the raw intact tighter-Radau endpoint of the earlier self-activation
maintenance experiment: its two complete G/N/R/E profiles are assigned to
cells (0,2) and (1,3), and its raw ligand concentration initializes all five
pools. There is no root polishing, imposed fate label, continuing reception
bias, or missing-state reset. These are numerical preparations, not zygotes
or independent developmental histories.

Run all four existing BDF/Radau original/tighter tolerance variants, maximum
step 0.25 and 401 observations: **32 integrations, zero equilibrium roots,
zero fits, new histories or experimental datasets**. Preserve internal states,
full ligand amounts and cumulative budgets, including partial solver failures.
Require normalized path agreement <=1e-7, eligible-positive log agreement
<=1e-5, physical-box tolerance 1e-12 and ligand-budget error <=1e-9. Compare
the two moving geometry inputs as well: normalized state discrepancy <=0.01.
A moving-versus-fixed effect is resolved only if it exceeds 0.01 and five
times each solver and geometry-input discrepancy; otherwise report it as
descriptive/unresolved, without retuning the transport or clock.

Report continuous G/N ranges and final-window profiles. An opposing-spread
screen requires both normalized gene ranges above 0.001 in the last 20 units;
maintenance also reports each cell's distance to its own and the alternative
initial profile. These are model-state descriptors, not biological identities.
Exactly uniform cell states/signals must remain uniform within 1e-8 when the
medium is blocked: heterogeneous cell-cell contacts alone cannot break that
invariant trajectory under identical per-capacity source/loss kinetics.

With an open, losing medium, a positive uniform steady signal is generally
impossible because its source-free pool has a negative ligand derivative at uniform F.
Differences from the uniform preparation are therefore potentially selected
by medium context. Use the full 21-variable Jacobian and explicit uniform/
stationarity eligibility; do not assert a classical graph-Turing factorization
or equilibrium stability from a nonstationary endpoint. An independent literal
equation reader checks saved rates, Jacobians, budgets and all outcome gates
without new solves. Bidirectional material feedback, polarity, moving division
and fresh zygotes remain subsequent tests; contact replay alone cannot qualify
those stronger claims.

## Completed mechanics and contact results

The repaired doublet panel passes **all six paths and the independent audit**.
Across its finer clocks, contact-area error against continuum Young balance
decreases **3.172% -> 1.393% -> 0.758%**, and fitted-angle error decreases
**0.3724 -> 0.0794 -> 0.0092 degrees**. Maximum relative volume error is
9.77e-15. The largest late energy span is 2.34e-5 of initial energy, below
the unchanged 1e-4 gate. Every free-surface/interface/rim subset moves, and
the distorted geometry becomes rounder and flatter without a shape projection.

For the finest larger-step path, the new local accounting controller reduces
the whole-run energy defect from the failed version's **14.4865% to 0.0558%**.
The worst whole-run defect among all six repaired paths is 0.0824%. The
independent reader checks all 217,073 accepted intervals and 616 retained
energy-accounting rejections; all accepted local guards pass. It detects no
nonlocal intersections at any of the 1,086 saved mesh-time records. Actual
paired mean timesteps differ by factors 1.98–2.00, so the comparison is not
two nominal caps collapsing to the same accepted clock. Paired area/R0-scale
position discrepancies and adjacent-mesh comparisons meet the registered gates.
This is qualification of **this distorted, fixed-bonded-topology test**, not a
proof for arbitrary initial surfaces or topology changes.

Compiled scalar triangle arithmetic gives a measured 6.09-fold speedup for
a 200-step trajectory and 8.73-fold for a warm single step, with maximum
coordinate difference 2.44e-15 against NumPy. These are CPU fixture timings,
excluding compilation; they are not a universal whole-development speedup.
The unsuccessful initial optimization and failed energy-budget panel remain
archived alongside the successful method.

The separate power-partition bridge passes independent reconstruction of all
112 accepted endpoints and their common initial geometry. Maximum face-area error divided by box-side
squared is 3.33e-16; maximum relative volume error is 1.51e-10. Independently
differenced constrained forces agree to 6.32e-9 in relative vector norm.
On the finest clock, the designated contact disappears in
**[0.034375, 0.0375]** and reforms in **[0.178125, 0.18125]**. Fifteen
checkpoints have a strictly separating medium; all 14 complete gap intervals
have exactly zero direct transfer across the absent cell-cell face. Other
routes through the graph or permeable medium remain explicitly distinguished.

Passive exchange conserves total amount to 6.67e-16. Between the two finer
mechanical paths, direct/medium concentration differences are 1.81e-4/4.83e-4,
below the 0.005 gate. Independent integration on each saved linearly varying
area path separates chemical forcing error from geometry error; the finest
concentration errors are 9.82e-9/7.62e-8. Finest mechanical dissipation closes
to 1.946%, below the prospective 2% gate; the coarser 6.925% and 3.764%
defects are reported rather than promoted. The preparation is externally
loaded and confined, so its contact rearrangement is not spontaneous tissue
shape symmetry breaking.

A final library review adds two safeguards without changing these archived
results. The compiled wrapper's cache fingerprint now includes its transitive
physical-reference file, preventing stale physics after a dependency-only
edit. Power geometry now reports and rejects contacts whose face dimension
is unresolved at geometric reconstruction tolerance; diagnostic-only output
cannot be consumed by mechanics or volume solves. An exact-rational predicate
distinguishes a true zero-area edge from a collapsed tiny positive face; it
does not replace area reconstruction or introduce a physical contact cutoff.
Read-only checks of all 113 distinct parent geometries show resolved contacts
and bitwise unchanged area, volume and wall-area arrays. This is not a claim
that arbitrary sub-resolution interfaces are accurately measured.

## Completed full-ligand replay

All **32/32 integrations**, eight solver comparisons and both geometry-input
comparisons pass the independent literal-equation audit. Maximum normalized
solver discrepancy is 1.93e-9 (gate 1e-7); eligible-positive log discrepancy
is 5.29e-9 (gate 1e-5). The largest ligand-budget residual is 4.83e-15,
with no physical-box violations. Four CPU workers complete the panel in
23.09 seconds; the independent saved-data reader takes 0.93 seconds.

| Preparation | Moving vs fixed maximum normalized response | Moving-input refinement error | Interpretation |
| --- | ---: | ---: | --- |
| Uniform cells (formation preparation) | 0.02252 | 0.0003883 | A resolved context-selected response |
| Transplanted opposing profiles (maintenance preparation) | 0.01763 | 0.0004248 | A resolved response with retained opposing profiles |

Both effects exceed the declared 0.01 floor and five times their respective
solver and geometric-input discrepancies. The marker coordinates themselves
carry the maximum effects; these are not merely changes in the unused medium
amount. In the finer moving formation preparation, late normalized G and N
ranges are 0.01193–0.01739 and 0.00834–0.01210, respectively. The fixed
preparation also develops smaller-than-maintenance opposing differences, so
motion is not necessary for the contextual split in this setup. Disconnecting
medium exchange preserves uniform intracellular states and cell-associated
signals to less than 1e-14 across all accepted and sampled states. This
control isolates a role for medium context under the stated source/loss law;
it is not evidence that a heterogeneous cell-cell graph spontaneously breaks
the exact uniform invariant trajectory.

The maintenance preparation retains strong opposing G/N profiles on all four
primary contexts. Every cell remains nearer its original than its alternative
initial profile throughout the final window; the minimum finer-moving margin
is 0.6024 in the declared normalized four-variable distance. The initial
profiles were transplanted from a different two-cell model, so this is
**chemical-profile retention under a changed context**, not autonomous
commitment or inheritance. No challenge-and-withdrawal or division occurred.

All 32 terminal states fail the declared stationarity criterion. Although
instantaneous frozen-endpoint Jacobians have negative spectral abscissae,
they are descriptive derivatives, not equilibrium-stability results. This
experiment neither demonstrates a Turing instability nor revises the older
developmental cohort claims.

The next coupling gate must account for chemical changes in material energy:
`energy change = -mechanical dissipation + material work + numerical defect`.
It needs matched feedback-off/on and fixed-contact controls and a coupled-clock
comparison. Polarity additionally needs an orientation law and the derivative
of an orientation-dependent surface energy. True curved multicell topology,
division and sample-linked experimental calibration remain separate gates.
