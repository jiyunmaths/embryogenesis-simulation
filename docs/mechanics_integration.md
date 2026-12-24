# From free three-dimensional mechanics to a coupled developmental model

This document connects numerical mechanics qualification to the longer-term
questions about changing contacts, signaling and cell identity. A numerical
pass permits the next engineering step; it does not establish biological
identity or experimentally validated embryogenesis.
Old failed studies remain failed. A new implementation must change the method
or answer a distinct physical question rather than relabel an old failure.

## Current result and its limits

Four numerical gates pass their independent saved-data audits:

| Component | Accepted result | Scope still missing |
| --- | --- | --- |
| Free-coordinate 3D doublet | Distorted free surfaces, shared interface and rim recover; volume, dissipation, mesh and timestep checks pass | Contact creation/separation, multicell topology changes and division |
| Force-driven contact/transport bridge | Contact loss and reformation, resolved medium gaps and conservative exchange pass | Curved multicell interfaces, a free tissue envelope and calibrated loading |
| Full spatial ligand replay | Moving contacts change chemical profiles beyond solver/input errors; established opposing profiles survive this window | Standalone one-way replay; autonomous identity and inheritance |
| Confined bidirectional coupling | Full chemistry, material work, polarity and moving contacts pass the 36-case gate; clamping chemical contacts gives resolved responses | Free curved multicell mechanics, development, autonomous identity and inheritance |

There are **no new developmental histories or experimental datasets** in these
tests. The six doublet paths, three contact paths and 32 chemical integrations
are numerical variants/preparations, not independent embryos. The repaired
36-case coupled panel uses 30 exactly inherited paths and six repeated paths,
with no new independent developmental histories. The experimental
prediction remains blocked by missing sample-linked loading metadata.

![Free-vertex recovery and a separate changing-contact transport test](images/mechanics-integration.png)

All new artifacts reside under
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/`.
The immutable folders are `free-vertex-mechanics-qualification-v1` (failed),
`free-vertex-mechanics-qualification-budgeted-v2` (passed),
`force-driven-contact-transport-v1` (restricted bridge, passed) and
`spatial-ligand-contact-replay-v1` (one-way replay, passed).
`bidirectional-contact-coupling-v1` remains failed; its separate sibling
`bidirectional-contact-coupling-clock-followup-v1` passes the original gates
and additional provenance/endpoint audit after a registered clock repair.

The compiled CPU mechanics is optional. Install it and the focused test tools
with `python -m pip install -e '.[mechanics,test]'`. The archived qualifications
record the exact NumPy, SciPy and Numba versions used; the package dependency
range is not a claim that every compatible environment has been qualified.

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

## Bidirectional confined contact model: prospective integration gate

The next step returns chemical state to mechanics in the **same restricted
power geometry**, without promoting it to a curved multicell embryo. Retain
the full spatial ligand system, source coefficients, capacities, initial
sites/volumes, t=0.002 tau and P=0.2 per chemical time unit above. Chemical
states and polarity are held fixed during each mechanical force evaluation;
contact polygons and their normals are reconstructed under every displaced
seed used by the force derivative.

Use a bounded continuous material response to N:

$$
r_i=\frac{N_i^2-N_*^2}{N_i^2+N_*^2},\qquad N_*=0.928.
$$

N_* is half the published circuit's N upper bound, chosen as an unfitted
engineering reference. For positive N this equals tanh(log(N/N_*)); the
rational expression has a regular value -1 at N=0 and needs no concentration
floor. No identity label or stored decision enters the response. Define

$$
\sigma_{im}=1+c_\gamma r_i,\qquad
\sigma_{ij}=0.6\left[1+\frac{c_\gamma}{2}(r_i+r_j)
                         -c_A r_i r_j\right].
$$

Use c_gamma=0.25 and c_A=0.35 when enabled, retaining wall tension 0.2 and
the declared loading springs. The minus sign in the last term lowers contact
energy for similar responses; it is an adhesion-like constitutive assumption,
not a measured interaction between named embryonic cell types. These are
surface energies of explicit faces, not a calibration of the older diffuse
overlap attraction. The lower bounds sigma_im>=0.75 and sigma_ij>=0.24
retain positive isotropic energies.

For the polarity extension use

$$
E_{im}=\sigma_{im}A_{im}(1-\chi\mathbf p_i\cdot\mathbf n_{im}),\qquad
\mathbf u_i=\frac{\sum_{f\in(i,m)}A_f\mathbf n_f}
                  {\sum_{f\in(i,j),\ j\ne i}A_f},\qquad
\frac{d\mathbf p_i}{d\tau}=\frac{\mathbf u_i-\mathbf p_i}{10}.
$$

The numerator sums cell-medium faces, the denominator all intercompartment
faces, and box-wall faces enter neither. Set u=0 if the denominator is zero.
Use p(0)=0 and chi=0.35 when enabled. The exact frozen-u exponential update
preserves |p|<=1 without clipping because |u|<=1. It represents an exposure
direction with a relaxation time, not resolved apical proteins or a measured
apical-domain inheritance law. Normal dependence is a new phenomenological
face-energy law; it differs from the older phase-field radial-position law.
For an isolated cell surrounded entirely by medium, the linear normal term
integrates to zero on a closed surface. Over a wall-free aggregate it also
cancels if all sigma_i p_i coincide. Its role here is exposure/contact-boundary
coupling, not isolated-cell elongation or a general apical-tension calibration.

Use an explicitly first-order split. First advance frozen-material mechanics;
its **actual accepted** h determines Delta_tau=h/0.002. Then advance all ligand
and intracellular states over that chemical interval with linearly varying
endpoint contact areas. Finally relax polarity toward the new geometry's u.
For fixed-chemical-contact controls, retain the initial conductances throughout;
mechanics and polarity still evolve. A bounded local mechanical accounting
guard uses the relative/128-epsilon rule above, retaining every rejected
attempt. A physical failure is not hidden by a new outer retry. The controller
tolerance is part of the clock specification and becomes stricter as the
timestep cap is refined.

Changing material coefficients performs work. At identical new geometry,
record the energy change caused by chemistry W_chem and subsequently by
polarity W_p, separately from mechanical dissipation Q=h D. Audit

$$
E_{\rm final}-E_{\rm initial}+Q-W_{\rm chem}-W_p
   =\text{numerical defect}.
$$

Do not require total energy to decrease while active material parameters
change. Preserve old/new geometry, chemical and polarity states, full internal
chemical solver states, material-work stages, actual clocks and rejected
mechanical attempts, so an independent reader can reconstruct this identity.

Compare four arms: feedback off; tension/adhesion response only; that response
plus polarity; and the full response with fixed chemical contacts. Polarity
dynamics remain active in all arms, with its mechanical action toggled by chi.
These controls assess the addition of polarity within this constitutive law;
they do not establish general biological necessity or sufficiency. Use both
the uniform and transplanted opposing preparations above. Both chemical
preparations use the same baseline geometry; enabling a material law at time
zero changes its coefficients, so subsequent relaxation can include a restart
transient. This is an engineering initialization, not an uninterrupted
developmental formation or maintenance trajectory. Paired mechanical
caps are 0.003125 and 0.0015625, with local accounting fractions 0.01 and
0.005; the full-polarity arm additionally uses cap 0.00078125 and fraction
0.0025 for both preparations. This is **joint timestep/controller refinement**.
A saved-data diagnostic of the already qualified passive contact path found
53/64 intervals above one-percent local accounting error, with maximum 3.0%.
Keeping the same one-percent guard at every nominal cap could therefore make
distinct caps collapse onto identical actual clocks. The prospective stricter
fractions avoid calling that a temporal comparison; require paired mean actual
step ratio >=1.5 as well. No new trajectories informed this clock choice.
Run tighter Radau and BDF references
(rtol=1e-12, atol=1e-14; internal chemical max step 0.25): **36 coupled
paths, no roots, fits, new histories or experimental datasets**.

Require physical-box error <=1e-12, ligand-budget error <=1e-9, relative
geometric volume error <=2e-10 and a finest mechanical work-budget defect
<=2%. Paired normalized chemical discrepancy must be <=0.01 in each arm;
the two finest full-arm clocks must agree within 0.001 and improve on their
coarser comparison. Require paired site/box-side discrepancy <=0.01 and
face-area discrepancy / maximum face area <=0.03. Coupled Radau/BDF normalized
state discrepancy must be <=1e-6, with eligible-positive log discrepancy
<=1e-5. The coupled solver bound allows mechanical finite-difference roundoff;
it does not revise the tighter pure-ODE replay gate. Independently reconstructed
areas must agree within 1e-8 times box-side squared and constrained force
directions within 1e-5 in relative norm. Check |p|<=1+1e-12 without clipping.
Preserve 401 chemical observations from dense output, without imposing those
observation times as mechanical timesteps; use nine shared mechanical clocks.
A numerical pass permits a bidirectional *confined contact*
model; it does not qualify free tissue shape, division or developmental
identity. An effect remains unresolved unless it exceeds its declared floor
0.01 and five times both the relevant solver and coupled-clock discrepancies,
with all applicable numerical gates passing. No production path is extended or retuned to
obtain a preferred pattern outcome.

## Free four-cell complex: prospective recovery gate

The confined contact bridge can change neighbors, but its faces remain planar
and its box is imposed. The next mechanics test removes that box. Four closed
cells share six triangulated interfaces, four internal triple lines and one
central junction. Shared vertex identifiers make each interface part of both
cell boundaries while counting it once in energy and friction. The same
area-gradient descent and volume-only correction used above now constrain four
volumes. Every vertex retains three moving coordinates; no sphere, interface
plane, contact angle, junction position or tissue axis is imposed during motion.
The cell adjacency and triangulation remain fixed. This does not implement
contact creation, detachment, remeshing, division or a cavity.

An independent stationary reference supplies quantitative targets without
fitting a simulated endpoint. Let q=gamma_contact/(2 gamma_medium)=0.6 and let
s_i be four unit vectors pointing toward the vertices of a regular tetrahedron.
Cell i is the part of a sphere of radius R, centered at
`(sqrt(6)/2) q R s_i`, lying in its central Voronoi region. Equal cell pressures
make the shared interfaces planar; their internal junctions meet at 120 degrees
and their free rims satisfy the Young angle 2 acos(q). Direct, independently
implemented surface and volume quadratures verify the reference. For each
cell volume equal to one and gamma_medium=1:

| Reference observable | Value |
| --- | ---: |
| Sphere radius R | 0.6809166021960416 |
| Free area per cell | 3.3770838049337395 |
| Area per shared interface | 0.5715233847647233 |
| Total surface energy | 17.623303590040965 |

These are stationary geometric targets, not a proof that the reference is the
unique or globally stable minimum. They are also not experimental observations.
Initial cells instead use q=0.4, a six-percent volume-preserving affine
distortion and a smooth local displacement of the interface and central
junction. A Newton correction restores only the four volumes. The preparation
is one deliberately distorted cluster, not a developmental history or a test of
spontaneous axis formation.

The registered panel has six trajectories: subdivisions 6, 9 and 12, each with
timestep caps 0.08 and 0.04 and respective local energy-accounting fractions
0.01 and 0.005. Run to time 180, sampling every 0.25; assess settling over
170–180. Require actual mean timestep refinement of at least 1.5, rather than
assuming that a smaller cap creates a finer trajectory. Compare both complete
recovery curves and final states. Prescribed transient limits are 0.001 for
energy relative to initial energy, 0.005 for free/contact areas relative to
their reference areas, and 0.005 for rigidly aligned vertex RMS divided by the
cell reference length. Tighter endpoint limits and all geometric, pressure,
volume, dissipation and mesh gates are specified in the frozen protocol.
The endpoint force/dissipation identity uses the larger of its measured rates
and the characteristic rate `gamma_medium^2 * mobility` as its normalizer.
A pressure-only static fixture showed why this floor is needed: the exact
projected force vanishes, while floating arithmetic leaves an energy-rate
residual of 8.79e-16. Dividing only by the vanishing measured rates would report
an order-one relative defect. This normalization is fixed before any recovery
trajectory is run.

Static sampling of the exact curved reference already produces interface-area
errors of 12.46%, 5.74% and 3.27% on those meshes after enforcing discrete
volume. The prospective area limits therefore tighten from 15% through 8% to
5%, with decreasing error also required. This known chord error is separate
from force balance, stationarity and temporal error; a reference mesh does not
pass dynamics merely because it was sampled from spheres.

An independent reader rebuilds triangle energies, four-cell volume gradients,
constrained velocities, geometric readouts and all paired comparisons from
saved arrays. It checks each closed cell, the outer envelope and unique physical
triangles, allowing their declared shared edges and junctions. Intersection
checks at all 721 snapshots establish sampled embeddedness; they do not prove
collision freedom between snapshots. Internal dissipation accounting uses the
archived accepted-step records, with independently rebuilt endpoint energies.
All six paths, all three timestep pairs and the mesh comparisons must pass
before this particular fixed-topology preparation is qualified. The older
failed studies and the experimental prediction remain unchanged.

## Memory repair and bounded execution of the coupled panel

The 36-path bidirectional panel was interrupted twice. Eight completed reviews
are retained exactly; eight unfinished folders from each interruption are
preserved separately as diagnostic prefixes. None is used as a restart state.
The remaining 28 cases restart from their registered initial states.

Repeated, non-evolving probes isolated an allocation leak in the installed
NumPy 2.4.0: `eye`, vector-to-matrix `diag`, and `fill_diagonal` write through
`flatiter`, retaining allocations. This agrees with the upstream
[NumPy issue 30508](https://github.com/numpy/numpy/issues/30508) and its
[eye reproducer](https://github.com/numpy/numpy/issues/30618). Replace these hot
operations in `power_partition.py`, `spatial_ligand.py` and
`contact_coupling.py` with dtype-preserving indexed diagonal writes and a
read-only Cartesian basis. Do not change any force, reaction, transport,
timestep, tolerance, observation clock or acceptance gate.

| Non-evolving stress test | Retained allocation before | After |
| --- | ---: | ---: |
| 1,000 geometry evaluations | 145,008,815 bytes | 815 bytes |
| 10,000 chemical RHS evaluations | 27,840,487 bytes | 535 bytes |

Geometry RSS growth falls from 162.5 MB to 0.33 MB in the same probe; chemical
RHS RSS growth falls from 26.9 MB to zero. These are allocation measurements,
not whole-study peak-memory guarantees. The saved path arrays themselves are
only about 1.8–3.4 MiB uncompressed per completed case.

All 84 focused tests pass, including three allocation-growth regressions.
Representative initial/middle/final geometry, real and complex RHS/Jacobians,
and eight complete coupled steps match the untouched frozen implementation
bit for bit: 2,900 arrays and 2,294 scalar floats. This establishes an
allocation-only repair; it does not add a new biological result.

Keep the active environment unchanged for this continuation. New installations
exclude NumPy 2.4.0 in package metadata. The original study's frozen source and
eight completed cases remain immutable. A separately pinned
`memory_safe_runtime_v2` supplies the repaired models, and each new case records
its runtime-manifest hash. The original registered driver and scientific
configuration remain in use.

The new supervisor runs four freshly spawned processes, with **one case per
process lifetime** and one native numerical thread per worker. It samples RSS
every second, enforces 1 GiB RSS and 4 GiB address space per worker, caps
aggregate RSS at 6 GiB, and preserves at least 16 GiB host available memory.
It stops on a guard or worker failure and retains diagnostics without an
automatic retry. Independent fixtures test failed-review retention, interruption
archival, overlapping fresh workers and both memory guards.

All runtime, equivalence, stress-test and restart evidence is under
`bidirectional-contact-coupling-v1/memory_safe_runtime_v2/`,
`execution_resume_2_preflight/` and `execution_resume_2/` in the data4 benchmark
folder. A running heartbeat is `execution_resume_2/status.json`; numerical and
scientific assessment still requires all 36 paths and the independent audit.
The free four-cell recovery panel has not been launched during this repair.

## Original coupled panel: preserved incomplete control

The memory-bounded continuation has finished its 28 assigned cases in 53.25
minutes, retaining the other eight original completed cases. Peak sampled
worker RSS is 117.42 MiB, and no memory guard fired. The queue has 36 review
records, but only **35 of 36 trajectories reached the registered endpoint**.
The original completed reviews and interrupted diagnostic prefixes retain
their recorded hashes. Runtime/source checks also validate all 72 pinned
source, parent and evidence files, all 28 runtime provenance labels, and the
initial source arrays for all 36 cases. The earlier bitwise runtime comparison
covers short prefixes and representative geometry/RHS/Jacobian evaluations;
it is not a whole-trajectory equivalence test of the 28 new cases.

The incomplete path is
`maintenance__full_fixed_contacts__level0__Radau`. Its last accepted
mechanical time is 0.12499999999999996, three floating-point increments below
the shared observation target 0.125. The driver requests the remaining
4.163336342344337e-17; three Armijo backtracks reduce it to
5.204170427930421e-18. Adding that interval advances neither the mechanical
clock nor its mapped chemical clock. The explicit clock guard rejects it
before chemistry is called. This is a diagnosed observation-boundary precision
failure, not evidence of chemical instability. The saved prefix remains
incomplete and does not satisfy the gate. A separate assessment defect compares
five saved mechanical observations with nine expected observations and raises
a broadcasting error; it does not cause the integration failure.

The source reports 35 passing paths, 17/18 passing Radau/BDF comparisons and
19/20 passing coupled-clock comparisons. Both unavailable comparisons require
the incomplete coarse fixed-contact Radau control. Among available comparisons,
maximum normalized solver disagreement is 1.174e-10. The two finest full-arm
clocks differ by 2.588e-5 for formation and 2.941e-5 for maintenance, below the
registered 0.001 bound. All 11,304 accepted coupled intervals, including the
failed case's 118-interval prefix, completed their chemical subsolve; zero
chemical subsolves failed. These checks do not replace the missing control.
The first independent saved-array audit finishes in 376.4 seconds. Input
integrity passes and every source comparison/effect classification agrees;
35 cases pass and the same incomplete control fails endpoint/observation
coverage, including the last force-check time. The reader finds no additional
failed physical checks in the completed paths. It reconstructs 11,304 accepted
intervals and checks 263,737 saved chemical states. The largest relative volume
error is 1.9993e-10 against the 2e-10 limit, so this passing quantity has little
margin; the largest work-budget defect is 0.69495% against 2%. All original protocol, source,
parent, raw-case and runtime-overlay files remain byte-identical across the
audit. Its numerical qualification and all effect-acceptance flags remain
false. Peak combined audit RSS is 0.354 GiB. No simulation or gate is changed
during this review.

The following magnitudes reconstruct exactly from the common level-1 Radau
observations. They are maxima over time and the normalized chemical coordinates,
not percentages of cells or independent-history effect sizes. **All eight
effect-acceptance flags remain false** under the whole-panel gate.

| Chemical comparison | Formation start | Maintenance start |
| --- | ---: | ---: |
| Tension/adhesion response versus feedback off | 0.003528 | 0.001360 |
| Addition of polarity to tension/adhesion response | 0.002156 | 0.001532 |
| Full material/polarity response versus feedback off | 0.001427 | 0.001988 |
| Full response with moving versus fixed chemical contacts | 0.021947 | 0.018848 |

The incremental material/polarity effects are below the declared 0.01 floor.
Moving-versus-fixed contacts exceed that size floor, but remain provisional;
the maintenance comparison also lacks its registered coarse-control uncertainty.
Mechanics still runs in the fixed-contact chemical control: only chemical
conductances are held at their initial values. Thus this comparison tests the
transport path through changing contacts, not mechanics on versus mechanics off.

For the formation start, full-arm late G and N cell-to-cell ranges are
0.01039–0.01675 and 0.00726–0.01166 after normalization. Fixed conductances
also produce variation, with larger late G/N ranges in this preparation.
All four cells retain negative normalized G-minus-N contrast throughout the
late window; the result does not demonstrate formation of opposite marker
identities. For the maintenance start, every cell retains its initial continuous
contrast sign at all 401 archived chemical observations and stays closer to its
original than the opposite four-coordinate profile. The smallest late distance
margin in the full arm is 0.59859 at level 1 and 0.59858 at level 2. This is
profile retention through chemical time 100, without a test of autonomous
identity, long-term stationarity or inheritance.

Mechanics does respond: full versus feedback-off paths differ in site positions
by up to 0.01291/0.02547 box sides and in shared areas by up to
0.06447/0.08347 of the largest face, for formation/maintenance respectively.
The same selected contact disappears and reforms in all matched arms. These
are responses in one engineered loading preparation with two chemical starts,
zero new developmental histories and no experiment excluded from fitting.
They do not establish spontaneous tissue-axis formation or calibrated embryo
shape. Initial material changes can include the declared restart relaxation.

The next bounded repair is observation-boundary clock planning, with regression
coverage for these exact clocks, mechanical backtracking, chemically integrated
boundary output and genuinely nonadvancing intervals. Partial-case assessment
also needs shape-safe handling. Any clock repair must preserve the exact
requested-step cap: simply enlarging the preceding capped request to reach the
target would violate that gate. Compensated accumulation is a candidate for
testing, not a validated repair. Preserve this failed panel and its first audit;
any affected-control repeat belongs to a separately recorded follow-up. At the
original review, no repair or new trajectory had been launched. The free curved
four-cell recovery panel and the missing-input experimental prediction remain
open.

The machine-readable [joint review receipt](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/bidirectional-contact-coupling-v1/analysis/results_review_2026-11-09/review.json)
links the original and independent reports by hash. Its folder also preserves
the reproducible clock/source and control-arithmetic diagnostics, including the
exact-cap caveat. The unchanged first reader report is
`analysis/independent_review.json`; first-attempt process and integrity evidence
is `analysis/audit_attempt1/` under the study root.

## Separately registered observation-boundary repair

`ContactCoupler.step` now accepts an optional declared mechanical observation
endpoint. The mechanical request, accepted interval, force law, Armijo search
and local work guard remain unchanged. First require both native clocks to
advance. Only when the full requested interval was accepted and its native
endpoint is within **four representable neighbors** of the declared boundary,
use that exact boundary for clock mapping. The window is constructed by four
successive `nextafter` operations on each side, accounting for unequal spacing
on opposite sides of a power of two. This is a declared rounding policy, not
a larger physical timestep tolerance. A backtracked interval is not completed
by this rule; a genuinely nonadvancing interval still fails.

Chemistry integrates to the mapped endpoint, including the small rounding
remainder. Chemical states are never assigned forward without integration.
Every new accepted-step record preserves the native clock, requested
observation, correction and whether the hint was supplied, alongside the
existing interval/endpoint clock residuals. The original exact timestep-cap
checks and all physical, work, solver, refinement and effect gates remain.
Incomplete source assessment now checks observation shapes before comparison,
uses matching chemical-reference prefixes, and accounts for work through the
last accepted endpoint rather than an older observation snapshot.

All 96 core mechanics/chemistry tests and 26 driver/workflow fixtures pass.
The real saved-state regression exactly reproduces the old accepted step and
its subsequent failure. The repaired capped step retains bitwise-identical
sites/weights and every mechanical attempt/guard value, while integrating from
tau 60.93749999999998 to 62.5 with one boundary observation. Its normalized
chemical change relative to the old endpoint is 5.46e-17; box violation is zero
and ligand-budget residual is 8.11e-16. This is a bounded numerical regression,
not a production continuation from a diagnostic state.

Before execution, a saved-clock applicability audit identifies six affected
paths: maintenance, level 0, `cgca`, `full` and `full_fixed_contacts`, each with
Radau and BDF. All six restart from the original registered initial states.
The other 30 paths have zero policy corrections on every saved accepted
interval and are copied byte-for-byte. The independent audit also reconstructs
their applicability; they are not merely assumed unchanged because the
corrections would be small. The new sibling study is
`bidirectional-contact-coupling-clock-followup-v1`; its manifest pins the
original failed panel and first audit, the repaired source, preproduction
evidence and exact inherited folders. It retains the same 36-case comparison
and adds no histories, fits or scientific parameters.

Four fresh spawned workers run at most one case each, with 1 GiB RSS and
4 GiB address limits per worker, 6 GiB aggregate RSS and a 16 GiB available
memory reserve. There is no automatic retry. Once the six repeats finish,
the unchanged original literal-equation reader audits the full 36-case set;
an additional wrapper checks source provenance and every inherited/new
observation-boundary decision. Final acceptance requires both audits and the
original source-panel gates, recorded in `analysis/joint_assessment.json`.
The original failed panel and audit remain unchanged.

### Accepted follow-up result

All six repeats complete in 520.3 seconds; the largest sampled worker RSS is
92.83 MiB. Every new path has one recorded boundary correction, at most
4.1633e-17 in mechanical time. The five previously complete repeated paths
differ from their original chemical observations by at most 2.277e-13 after
normalization. The formerly failed Radau control matches all 250 shared
chemical observations exactly and now reaches the full endpoint. Its original
partial record remains incomplete in the original study.

The reconstructed panel passes **36/36 cases, 18/18 solver comparisons and
20/20 coupled-clock comparisons**. The unchanged independent equation reader
audits 11,372 accepted intervals and 264,292 saved chemical states; all 1,672
per-case Boolean checks pass. Its source outcome/classification comparison
has no mismatch, and all raw inputs remain unchanged. The additional wrapper
independently verifies all 30 inherited paths and six corrected paths, with
source, parent and preproduction pins unchanged across the audit. The joint
qualification is true. Reader time is 374.9 seconds; the complete supervised
audit takes 382.5 seconds and peaks at 365.58 MiB combined RSS.

The largest relative volume error remains 1.9993e-10 against the 2e-10 limit,
with little margin. The largest work-budget defect is 0.69495% against 2%,
independent force discrepancy 8.415e-8 against 1e-5, and ligand-budget residual
7.852e-15 against 1e-9. These qualify this preparation under the registered
gates, not every geometry or parameter regime.

Exactly two of eight chemical effects meet the size, uncertainty and joint
qualification requirements: moving versus fixed chemical contacts gives
0.021947 for formation and 0.018848 for maintenance. The corresponding
coupled-clock uncertainties are 5.614e-5 and 5.897e-5. All material/polarity
increments remain below the declared 0.01 floor. The effect magnitudes and
level-1 profile observations are unchanged from the original provisional
review because those paths were verified unaffected and retained exactly.
The repaired controls resolve qualification, not a change in the scientific
response magnitude.

Opposing transplanted profiles persist through the tested maintenance window;
the formation start does not generate opposing marker-profile groups. This
supports a resolved contact-transport response within bidirectional coupling,
without establishing autonomous identity, inheritance, a tissue axis or an
experimental prediction. The preparation is still one confined four-cell
geometry with two chemical starts and zero new developmental histories.

The [final joint assessment](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/bidirectional-contact-coupling-clock-followup-v1/analysis/joint_assessment.json)
is the authoritative acceptance record. The [saved-data assessment receipt](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/bidirectional-contact-coupling-clock-followup-v1/analysis/results_assessment/receipt.json)
pins the reproducible old/new comparisons and interpretation. Free curved
four-cell recovery remains the next mechanics gate; it has not been launched
as part of this numerical repair.

## Free curved four-cell execution

The registered six-path panel above is now frozen and launched in
[its own archive](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/free-four-cell-mechanics-qualification-v1/protocol.json).
The physical step, force law, initial preparation, duration and acceptance
thresholds are unchanged. A storage adapter streams every accepted diagnostic
and attempted step into column journals instead of retaining dictionaries for
the whole trajectory. Saved prefixes are diagnostic evidence, not restart
states. The observation clock uses the same native-advance-first,
full-request-only four-neighbor convention described above.

An allocation-only indexed-write repair removes the NumPy diagonal-allocation
leak from surface observations. Geometry, gradients, forces and readouts agree
bit-for-bit with the preserved earlier source. Before production, 51 mechanics
tests and 47 storage, worker, audit and coordinator fixtures pass. A synthetic
200,000-step storage stress with all finest-mesh snapshots peaks at 154.5 MiB;
this is an execution check, not a recovery result.

Four fresh workers run at a time, with one trajectory per process, a 4 GiB
address-space limit, a 1 GiB RSS guard, a 6 GiB aggregate guard and 16 GiB host
memory reserve. The RSS guard checks sampled usage and completed-process
lifetime peaks. The independent reader then audits six cases and three
timestep pairs in separate bounded processes. There are no automatic retries.
The frozen coordinator joins source, independent and execution gates in
`analysis/joint_assessment.json`; qualification remains pending until that
record is complete. Running this panel adds one engineered preparation and
zero developmental histories, experimental datasets or parameter fits.

### Free four-cell outcome and next mesh gate

All six trajectories stop before the registered time 180. The coordinator
preserves the failed panel and does not launch a full-horizon audit or retry.
The maximum worker RSS is 197.97 MiB; the execution completes in 10.1 seconds
without a memory-limit failure. Preflight checks therefore qualify the
execution machinery, while the recovery test itself fails.

| Mesh subdivisions | Base stopping time | Refined stopping time |
| --- | ---: | ---: |
| 6 | 4.271641 | 4.280977 |
| 9 | 1.096953 | 1.098184 |
| 12 | 0.526016 | 0.527510 |

Every path reaches the 0.05 triangle-quality boundary beside the same outer
triple junction. The junction moves inward along an almost straight internal
triple line while its neighboring interior sample barely moves axially. Their
edge shrinks to 4.75–4.98% of its initial length, producing a sliver in shared
interface (2,3). The entire triple line and interface remain extended. The
final force field continues reducing this triangle's quality. Halving the
timestep changes the stopping time by only 0.11–0.28%, and finer meshes fail
earlier. These observations identify local mesh crowding during junction
motion; they do not demonstrate physical contact loss or cell collapse.

An independent literal-equation reader checks all 52 saved observations and
six actual accepted endpoints. All 58 frames have closed cell/envelope
manifolds and zero sampled intersections; maximum volume error is 1.812e-13.
Energy decreases, and independently reconstructed final velocities agree
within 5.25e-16. A separate bookkeeping audit checks all four volume
constraints, energy and accepted-time chains, and interface ownership. All
360 journal columns, containing 112,241 values, agree with the raw NPZ arrays;
there are no observation-clock corrections in these paths. Original sources,
raw arrays and failed records remain unchanged. The
[failure assessment receipt](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/free-four-cell-mechanics-qualification-v1/analysis/failure_assessment_2026-11-09/receipt.json)
archives the independent scripts, diagnoses and static repair evidence.

A static feasibility test moves interior samples 25% toward equal arclength
along each current triple polyline, holding its physical endpoints fixed
during this representation map. A volume-only retraction then restores the
four constraints. On the six failed meshes, quality improves to 0.243–0.250,
volume residuals are below 3.2e-15 and independent intersection checks remain
clear. Maximum contact-area perturbation is 3.82e-5 relative; maximum energy
jump is 1.68e-6 absolute. These are finite representation errors, not exact
invariance or evidence of successful mechanical relaxation. No new physical
trajectory uses this map.

The next qualification must treat junction-aware mesh redistribution as a
separate numerical operation. Record its geometry, area, volume and energy
changes separately from physical dissipation; bound accumulated errors and
check orientation, embedding and rigid-motion covariance. Preserve
force-driven junction movement, the area energy and four-volume constraints.
Then register and repeat temporal/spatial recovery comparisons. Since
tangential redistribution changes vertex labels' positions, declare an
observation parameterization or independent surface-distance comparison
before those runs. The failed panel and its original gates remain unchanged.

## Junction-aware mesh maintenance: registered follow-up

The follow-up adds [vertex_mesh.py](../embryo/vertex_mesh.py) as a separate
representation operation. The four physical mechanics modules are unchanged.
When minimum triangle quality falls below 0.20, interior samples of each
current triple polyline move 25% toward equal arclength. A bounded line search
can halve that fraction eight times. The raw map holds line endpoints and
off-line vertices fixed. The existing four-volume-only correction then
restores the volume constraints; its small endpoint movements are measured.
No reference sphere, plane, angle or axis enters the map. On the next physical
step, every vertex, including each junction, remains force-driven.

This map advances no physical time. If a physical step ends at `x_physical`
and mesh maintenance produces `x_mapped`, record its energy change separately:

$$
\delta E_{\mathrm{mesh}} = E(x_{\mathrm{mapped}})-E(x_{\mathrm{physical}}).
$$

The physical work balance is therefore

$$
E(0)-E(T)+\sum\delta E_{\mathrm{mesh}}
\;\approx\;\sum_k h_k D_k.
$$

Here `h_k` is an accepted physical interval and `D_k` is its initial physical
dissipation rate. Mesh energy loss is not assigned to that dissipation.
Both signed changes and sums of absolute changes are saved. Per-map energy,
patch-area, incident-normal and volume-correction limits, cumulative error
budgets and the 8,000-map cap are fixed in the
[prospective configuration](free_four_cell_mesh_protocol.json). A triggered
map that cannot satisfy its bounds stops the trajectory. Every accepted map
saves its before/raw/after coordinates, physical-step index, clock and hashes.

Tangential mesh redistribution can change vertex coordinates without changing
the physical surface. The new, prospectively declared positional acceptance
uses symmetric area-quadrature distances to triangles on matching free and
shared patches. Four closed-cell volume centroids supply rigid alignment.
The original vertex-index RMS remains a diagnostic. Surface RMS limits retain
the previous numerical values: 0.005 times the cell reference length over all
721 observations and 0.002 at the endpoint. These sampled surface distances
are not a Hausdorff certificate. All other physical, shape, timestep and mesh
gates retain their original thresholds.

Preproduction checks pass: 93 mechanics/mesh tests, independent geometric
fixtures and six saved curved-map examples. Independent before/raw/after
intersection checks pass; maximum map surface RMS divided by cell reference
length is 3.09e-5, below 5e-4. The planar sampling fixture changes vertex RMS
by 0.107 while surface RMS remains about 9e-17, demonstrating why the metric
amendment is needed. These are static checks. The subsequent six-path recovery
panel and full independent audit determine dynamic qualification; the earlier
failed panel remains failed.

### Moving triple-line maintenance and interface-interior extension

The first moving follow-up applies two accepted triple-line maps in each of
six paths, then stops on the registered quality-improvement requirement.
Stopping times are 12.66 on mesh 6, about 1.48 on mesh 9 and about 0.60 on
mesh 12. Independent inspection verifies all 12 map triplets and 126 saved
or actual endpoint frames. The physical work defects remain below 0.74% for
base clocks and 0.37% for refined clocks. The accepted maps satisfy their
representation budgets. Their [failure assessment](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/free-four-cell-mesh-qualification-v1/analysis/failure_assessment_2026-11-09/receipt.json)
preserves the original sources, journals and arrays.

The next limiting triangles join shared-interface interior samples to a
moving contact rim. Triple-line redistribution cannot move those interior
samples. A second, separately registered method therefore extends only the
shared-interface interiors. It first performs the existing triple-line map.
For each interface-interior vertex it computes the mean of its one-ring
neighbors from that same intermediate snapshot, relaxes toward the mean with
the accepted mapping fraction, and projects the result to the nearest point
on its **old incident interface triangles**. All interior updates are assigned
simultaneously. Interface boundary samples are excluded from this stage;
free-surface interiors remain unchanged by the raw map. The usual four-volume
correction follows. This uses actual current facets, without fitting a plane
or imposing an equilibrium surface.

The v2 protocol retains the v1 field name
`require_raw_map_endpoints_and_non_line_vertices_exact`. Its explicit
`interface_interior_map` amendment extends the movable set to interface
interiors: the implementation and independent reconstruction require exact
raw preservation of endpoints and **nonmovable** vertices. They do not require
all non-line vertices to remain fixed. This is an inherited field-label
ambiguity; the frozen protocol is preserved, including the explicit v2 rule.

The [interface-maintenance protocol](free_four_cell_interface_mesh_protocol.json)
retains every physical parameter, original shape/refinement threshold,
representation-error limit and resource cap from the first follow-up.
The original triple-line API and its numerical outputs are preserved. Before
new moving runs, 112 core tests and 25 independent geometric fixtures pass.
All six newly failed donor meshes are repaired statically: minimum quality
rises from 0.192–0.200 to 0.312–0.344. Independent map surface RMS divided by
cell reference length is at most 5.35e-5; before/raw/after intersection checks
pass. These static results do not qualify recovery to time 180. The second
six-path panel requires its own complete dynamic and saved-data audits.

The first interface-maintenance execution was interrupted by the launcher's
advisory progress reader: a progress snapshot was missing between its existence
check and read. Four paths had started; the two finest paths were still queued.
No path completed. All 139 frozen source hashes remain intact. A worker also
reported a compiled-volume error during the shutdown window; a termination
artifact is plausible but was not established by that interrupted run alone.

An execution-only repair now treats a missing progress snapshot as unavailable
and records malformed JSON as an explicit status warning. Authoritative raw
and mesh-file checks remain strict. Ten targeted reader tests, nine coordinator
tests and eleven resource/interruption checks pass. The separately frozen
[execution follow-up](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/free-four-cell-interface-mesh-execution-followup-v1/protocol.json)
restarts all six paths from their original prepared states. The scientific
configuration, physical modules, mesh mapper, thresholds and resource limits
are bitwise unchanged; only the advisory reader/callback and its test receipt
change. Interrupted prefixes are preserved and are not restart states.

### Completed interface-maintenance panel and remaining gates

All six paths now reach time 180, with 721 saved surfaces each. They use one
engineered four-cell preparation at three mesh sizes and two numerical clocks;
they are not six developmental histories. Peak simulation-worker RSS is
256.79 MiB. The full independent audit also finishes, using at most 119.70 MiB
per worker. The early mesh-collapse barrier is resolved for this preparation.

The source panel's summary writer then encounters four NumPy Boolean values
that its direct JSON writer cannot serialize. A separate reporting-only helper
reconstructs the summary using the **frozen harness's existing** `jsonable`
function. All numerical and gate values are preserved; nine regression checks
pass. The original stopped coordinator/completion files remain unchanged.
Because that coordinator never reached its audit stage, the same frozen,
bounded independent auditor was launched separately on the completed arrays.
No physical trajectory was repeated to repair the summary.

The [final receipt](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/free-four-cell-interface-mesh-execution-followup-v1/analysis/final_assessment_2026-11-09/receipt.json)
links the complete evidence. The authoritative derivative join is
`analysis/reporting_repair_2026-11-09/joint_assessment.json`, alongside its
source review and repair receipt. It reports **qualification false**. The
original automatic `analysis/joint_assessment.json` was never created; it is
not silently substituted or overwritten.

All **44 accepted maps** pass independent reconstruction, before/raw/after
embedding, four-volume, surface-distance, energy and cumulative area/work
budgets. Maximum map surface RMS divided by reference cell length is
1.0064e-4, below 5e-4. Maximum absolute map energy change divided by pre-map
energy is 5.1003e-7, below 1e-6. Maximum incident-normal displacement divided
by reference length is 4.8464e-4, below 5e-4. These finite changes are recorded
representation errors, not exact invariance or physical dissipation.

Across all paths, maximum volume error is below 2.0e-13 and the largest
physical-work budget defect is 0.712%, below 1%. Late energy-span checks pass.
The independently reconstructed results still fail the following original
requirements:

| Mesh subdivisions | Raw facet rim residual / free tension, refined path | Raw-residual limit | Late full RMS speed / reference length, refined path | Mean actual step ratio, base / refined |
| --- | ---: | ---: | ---: | ---: |
| 6 | 0.51762 | 0.40 | 5.987e-5 | 1.7011 |
| 9 | 0.33934 | 0.25 | 2.437e-4 | 1.1660 |
| 12 | 0.23807 | 0.18 | 3.852e-4 | 0.9581 |

The speed limit is 1e-4; the required actual-step ratio is at least 1.5.
Thus raw rim-force checks fail at every mesh size, and medium/fine settling
and actual temporal refinement fail. Nominally halving the requested step
does not establish refinement: the fine nominally refined path actually
uses a larger mean accepted step. Surface comparisons pass at all 721 common
times, with maximum patch RMS/reference length below 9.74e-5 and endpoint
values below 8.68e-7. That close geometric agreement does not override the
failed clock-separation requirement.

Energy, contact-area and fitted-radius errors decrease with mesh refinement.
The fitted Young-angle error is 0.004756, 0.004870 and 0.003442 radians on
the refined paths. Its small first increase exceeds the registered monotonic
trend allowance, so that mesh gate also remains failed.

![Six completed numerical recovery paths and their remaining source failures](figures/free_four_cell_mesh_recovery_20261109.png)

The figure uses source readouts only. Its generating script, input hashes
and full independent results are archived with the final receipt.

The original floating embedding audit flags 27 triangle pairs in 23 of
the 4,326 saved frames. A separate exact-rational diagnostic checks the
complete flagged-pair list: **all 27 contacts consist only of their legitimate
shared vertex**, with no nonlocal segment or area overlap. Twelve fixtures,
972 vertex-order permutations and 27 triangle swaps pass. A tolerance-admitted
near-plane point displaces the floating routine's reconstructed contact line;
near-parallel arithmetic also causes tiny offsets in two pairs. These explain
the reported false positives. Original embedding flags are retained. This
diagnostic covers the reported pairs, not all unflagged pairs or the geometry
between observations; the collision routine still needs a qualified repair
before future acceptance depends on it.

Saved-state diagnostics show predominantly tangential endpoint motion.
The decomposition retains transverse rim/triple-line motion and every junction's
full velocity; it does not discard motion of the contact boundary. Tangential
motion still changes finite polyhedral areas, and it cannot retrospectively
replace the registered full-speed gate. The raw rim conormal sum is only one
part of the discrete area/pressure force. Its algebraic cancellation with
patch-curvature and pressure terms is not independent evidence of equilibrium.
Static meshes sampled from the continuum stationary-reference construction
already pass the raw-rim limits, so finite-facet bias alone does not explain
the achieved excess. They are not equilibria of the discrete facet energy.

An endpoint-only linear stiffness calculation gives a practical next test.
With frozen pressure and area weights, the largest eigenvalues of the
four-volume-projected, mass-normalized Lagrangian Hessian are approximately
542.10, 2169.07 and 3506.94. For mobility 0.05, their frozen linear explicit
Euler limits are about 0.0738, 0.0184 and 0.0114. Finite-difference refinement,
symmetry and eigenvector-residual checks pass. Candidate base/refined caps
with a safety margin are 0.03686/0.01843, 0.009211/0.004606 and
0.005697/0.002849. These are **not global stability guarantees**: initial,
intermediate or remapped states can be stiffer. First test actual clock
separation in a bounded comparison; keep the physical, representation,
settling and spatial gates. No additional physical paths were launched for
these diagnostics, and general mechanics/developmental integration remains
unqualified.

### Short actual-clock separation pilot

The [clock-pilot protocol](free_four_cell_clock_pilot_protocol.json) registers
twelve standalone probes before another complete recovery panel. Each of
three meshes uses the same pinned starting vertices for its two clocks,
both from the prepared state and from the preceding refined path at time 170.
Prepared-state probes last 3 time units; mature-state probes last 2. They
store surfaces every 0.25 units, giving 13 and 9 observations respectively.
The longer early window includes the coarse mesh's historical first map.

| Mesh subdivisions | Base requested cap | Refined requested cap |
| --- | ---: | ---: |
| 6 | 0.032 | 0.016 |
| 9 | 0.008 | 0.004 |
| 12 | 0.005 | 0.0025 |

These rounded caps lie below the endpoint-only candidate bounds. Actual
accepted steps, rather than requested caps, determine success. Every one of
the six pairs must reach a mean-step ratio of at least 1.5 and pass the
registered surface comparisons; independent volume, work, clock and mesh-map
accounting checks must pass for every path. Force formulas, target volumes,
material parameters, connectivity, map method and representation-error limits
remain fixed. Abort limits are 10,000 physical steps and 64 maps per probe.
There is no automatic retry, alternative donor time or post-result extension.

The mature geometry is copied without retraction or inferred volume targets.
Each probe starts a local clock and a fresh cumulative representation/work
ledger. It is a standalone geometry restart, **not** an exact resumption of
the parent's cumulative ledger. Baseline finite-volume, manifold, quality and
embedding checks precede launch. Saved-frame floating embedding observations
are reported diagnostically; unchanged before/raw/after map embedding checks
remain mandatory. The original full-panel force, settling, embedding and
spatial requirements are neither waived nor passed by this short pilot.
A successful pilot only supports trying the smaller clocks over the full
trajectory. It adds zero developmental histories or biological claims.

The pilot completes all twelve physical probes and eighteen independent
case/pair audits in about one minute. All primary pilot checks pass:

| Mesh subdivisions | Prepared-state actual mean-step ratio | Mature-state actual mean-step ratio |
| --- | ---: | ---: |
| 6 | 2.0000 | 2.0000 |
| 9 | 1.9722 | 1.9688 |
| 12 | 1.9903 | 1.9950 |

All ratios exceed 1.5. Maximum paired patch-surface RMS/reference length is
6.486e-5 over the observation window and 6.092e-5 at an endpoint, below
the respective 0.005 and 0.002 limits. Independent audits pass all 22 applied
map triplets. Volume error stays below 1.76e-13 and whole-window physical-work
defect stays below 0.649%. No floating BVH flags occur at the 132 saved
observations. Internal dissipation still comes from accepted-step diagnostics;
the auditor independently reconstructs endpoint energies and map jumps, then
checks the archived work/clock arithmetic. It does not reconstruct unprovided
internal vertex states. Peak RSS is 198.88 MiB per simulation worker and
88.79 MiB per audit worker.

The [joined pilot assessment](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/free-four-cell-clock-separation-pilot-v1/analysis/joint_assessment.json)
records `pilot_passed: true` and `full_mechanics_qualified: false`. This tests
six pairs within one reused preparation, not six or twelve independent
histories. Smaller clocks now have direct short-window support in both
early deformation and mature relaxation. They still need a complete time-180
comparison before temporal convergence can be claimed for recovery. The
earlier raw-rim, full-speed settling and fitted-angle spatial failures remain
open, and no full recovery repeat was launched as part of this pilot.
The [final saved-data receipt](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/free-four-cell-clock-separation-pilot-v1/analysis/final_assessment_2026-11-09/receipt.json)
verifies 275 evidence files, including frozen inputs/sources, case arrays,
worker results, donor provenance and every map journal. Both execution stages
are finished; no simulation or audit remains active.

### Full recovery at the pilot-supported clocks

The [full clock-refinement declaration](free_four_cell_clock_refinement_protocol.json)
extends the passing pilot to all 180 time units. Six new numerical paths start
from the same prepared time-zero vertices, volume targets and connectivity as
the original panel: meshes 6, 9 and 12 each use the base/refined caps
0.032/0.016, 0.008/0.004 and 0.005/0.0025. Local energy-accounting fractions
remain 0.01/0.005. No mature restart or retained partial trajectory is used.

The exact parent configuration and all inherited source files remain frozen.
A separate `clock_refinement` declaration supplies the active mesh-specific
case caps; the inherited parent clock entries remain historical. The original
physical execution and complete case/pair/spatial summary functions are called
unchanged. The full independent auditor changes archive admission only;
its other thirteen functions are byte-identical to the parent version.

Every path must supply all 721 observations and satisfy the original case
checks, including force balance, the time-170–180 full-speed/energy settling
window and sampled embedding. Each of the three same-mesh pairs must have
an actual mean-step ratio of at least 1.5 and pass the complete observation
comparisons. Original spatial trends, pressure, work, volume, map and surface
requirements remain mandatory. Earlier collision false-positive diagnostics
do not automatically override this panel's original floating embedding gate.

Preflight passes 29 driver, 19 coordinator and 22 audit guards, plus 24 static
starting-geometry checks. Requested step, map and memory ceilings remain
200,000 steps/path, 8,000 maps/path, 1 GiB RSS/worker, 4 GiB address space/worker,
6 GiB aggregate RSS and 16 GiB host reserve. Four fresh simulation workers and
then two fresh audit workers use one native thread each. There is no automatic
retry or adjustment of the horizon, thresholds or starting geometry.

Frozen study:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/free-four-cell-full-clock-refinement-v1/`.
All six paths and all nine independent case/pair tasks are complete. Each path
supplies all 721 observations through time 180. The coordinator records
`assessment_complete: true, qualified: false` in
`analysis/joint_assessment.json`; no simulation or audit remains active.
Total wall time is 21.42 minutes: 5.82 minutes for mechanics and 15.56 minutes
for the independent audit. Peak simulation/audit-worker RSS is 287.67/120.69 MiB.

| Mesh | Actual base/refined mean-step ratio | Maximum paired surface RMS / reference length | Full independent temporal result |
| --- | ---: | ---: | --- |
| 6 | 2.0000 | 6.4851e-5 | Pass |
| 9 | 1.9688 | 2.1796e-5 | Pass |
| 12 | 1.9870 | 1.5517e-5 | Fail: refined accepted-time sum |

All three actual ratios exceed 1.5 and all paired surface comparisons pass.
However, these facts do not imply that every full temporal gate passes. The
finest refined path has 72,664 accepted intervals whose exact sum exceeds
180 by 1.27552e-10, above the original 1e-10 absolute tolerance. An exact
rational ledger accounts for the excess through rounding of each native
`time_before + accepted_dt` addition. There are no endpoint snap corrections
and no unaccounted intervals. This is not merely an inaccurate reduction:
using `math.fsum` alone would not remove the excess in the saved intervals.
The original `accepted_clock_sum` and pair `accepted_time_refined` failures
remain recorded. A future clock repair requires qualification before reuse.

The principal mechanics failures persist:

| Refined mesh | Raw facet rim-force RMS / free tension | Registered limit | Late full RMS speed / reference length | Registered speed limit |
| --- | ---: | ---: | ---: | ---: |
| 6 | 0.51762 | 0.40 | 5.9945e-5 | 1e-4 |
| 9 | 0.33933 | 0.25 | 2.4360e-4 | 1e-4 |
| 12 | 0.23807 | 0.18 | 3.8334e-4 | 1e-4 |

Both clocks fail the raw facet rim-force gate on every mesh; both finer meshes
also fail late full-speed settling. The fitted Young-angle error rises from
0.00475594 to 0.00486972 rad between meshes 6 and 9, exceeding the allowed
1e-4 increase, before falling to 0.00344196 rad at mesh 12. The area, energy
and radius endpoint errors improve with mesh refinement and differ from the
parent refined-clock endpoints by at most 2.05e-7. Smaller timesteps alone
therefore appear unlikely to resolve the remaining force, settling and spatial
failures; this comparison does not identify their cause.

All 44 independent map triplets pass. Volume, work, manifold, quality and late
energy-span checks pass; maximum relative volume error is 2.00e-13 and maximum
physical work-budget defect is 0.4643%, below the 1% limit. Across the two
finer meshes, the floating embedding predicate flags 35 pairs in 26 frames.
Exact rational rechecking finds legal shared-vertex contact only for every
reported pair, with zero nonlocal penetrations among them. Twelve predicate
fixtures, 1,260 vertex permutations and 35 triangle swaps support this
diagnosis. It covers the reported pairs only, not every unflagged pair or
continuous motion; the original embedding failures remain unchanged.

The [final receipt](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/free-four-cell-full-clock-refinement-v1/analysis/final_assessment_2026-11-09/receipt.json)
archives the completed assessment alongside reproducible parent-comparison,
clock-ledger and collision diagnostics. Its manifest verifies 283 original
evidence files, including all 154 source pins and six input pins. No physical
steps, source edits, threshold changes or gate overrides were made during the
review. Next, qualify clock accounting and robust collision predicates, then
investigate spatial mesh-force and settling errors before another full repeat.
This remains one engineered fixed-topology preparation, six numerical paths
and zero new developmental histories; general 3D mechanics is unqualified.

### Exact clock and collision component qualification

The [separate component study](vertex_numerics_qualification.md) now passes.
It replaces repeated rounded clock addition with an exact accepted-interval
accumulator and replaces the full collision narrow phase with exact
shared-simplex predicates. Stored physical intervals, force formulas and mesh
maps are unchanged. Every original failed full-panel result remains preserved.

Long synthetic schedules contain 75,601 and 90,001 accepted intervals. The
first reduces the old 2.409e-10 interval-sum error to 2.435e-21 without changing
the 1e-10 tolerance; exact residuals carry between observations. An independent
intersection oracle and exhaustive small-geometry checks detect all 76 true
nonlocal contacts and agree on the 35 old false flags. A coarse saved snapshot
also agrees across all 64,620 face pairs with exact broad-phase exclusions.

Twelve matched short paths span meshes 6/9/12 and prepared/mature starts. All
six first physical steps match bit for bit; maximum coordinate displacement
between clocks is 6.605e-15 L. The independent audit verifies all accepted time
rows and every raw/journal pin. All 22 maps pass the original representation
and work budgets, and exact scans find no nonlocal intersections in all 66
candidate observations plus 66 native/candidate map states. Physical probes
take 24.63 seconds at 215.92 MiB peak RSS; independent review takes 32.51
seconds at 110.21 MiB. The scoped unit/regression suite passes 174 tests.

The [joined receipt](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/vertex-clock-collision-qualification-v1/analysis/final_assessment_2026-11-09/receipt.json)
qualifies these numerical components for subsequent vertex-mechanics tests.
It does not establish continuous collision safety or full time-180 mechanical
qualification. Original raw facet rim-force, finer-mesh settling and fitted
angle spatial failures remain open. Next, diagnose those errors on the
existing saved trajectories before another full recovery repeat. One reused
engineered preparation, zero developmental histories; no job remains active.
