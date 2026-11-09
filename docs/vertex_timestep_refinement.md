# Focused timestep check for the distorted free-vertex doublet

## Question and fixed scope

The [saved-data diagnosis](vertex_relaxation_diagnostics.md) found a rate-level
failure hidden by close positions: on the distorted fine mesh, the dt=0.02
accepted-clock dissipation predicted 2.904 times the late energy loss. The
dt=0.01 path closed its own budget, but could not establish convergence by
itself. This test asks whether **dt=0.01 and dt=0.005 agree in dissipation as
well as geometry** for that exact preparation.

Only one new trajectory is allowed. Reuse the immutable dt=0.01 path
`gm1-distorted-mesh1-dt1` from the original eight-path pilot, verifying its
configuration, arrays, source and prior audit by hashes. Load its exact
initial vertices and oriented topology for the dt=0.005 path. Load both target
volumes from the pinned parent configuration (they are not NPZ fields);
do not recreate a cap, repeat the distortion, or start from its mature endpoint.
The baseline array SHA-256 is
`e409ce63ee3accc40856897a9d542720b6f64c846027f6240c78556429910fef`.

Keep the original frozen mechanics and solver unchanged: the fine (9,36)
mesh, gamma_medium=1, gamma_contact=1.2, mobility=0.05, per-cell target volume
4*pi/3, fixed bonded topology and volume-only Newton retraction. Every vertex
has three moving coordinates. There is no remeshing, shape projection,
contact-angle resetting, chemistry, polarity feedback, or experimental fit.
The chosen mobility defines an uncalibrated clock.

Integrate from t=0 to t=60, with common saved coordinates every 0.5 and at most
200,000 accepted steps. The new timestep ceiling is 0.005; preserve actual
accepted intervals, all rejected attempts, volume corrections, and source
force diagnostics. No retries, replacement preparations, duration extension
or further timestep panel follows the outcome automatically. These two
numerical paths are one preparation, not independent developmental histories.

## Registered comparison

Let D(t)=sum_i m_i*|v_i|^2/mu be the nonnegative dissipation in the model's
area-weighted metric. In the fixed late window t=50–60, compare:

$$
L=E(50)-E(60),\qquad
Q=\sum_{k\;\mathrm{in}\;[50,60]}\Delta t_k D(X_k).
$$

Every accepted interval contributes to Q, using its start rate. Common saved
clocks are actual step endpoints. Also report a trapezoid using accepted
rates, and the complete t=0–60 budget, descriptively. Neither substitutes for
the registered start-rate late budget if it gives a more favorable answer.

The primary gates carry over unchanged from the diagnosis:

- Positive L and Q, both greater than 1e-12 times the initial energy.
- Each path's absolute difference between L and Q, divided by max(L,Q),
  at most 5%.
- Each path's sampled late dissipation integral versus Q differs by at most
  5%. This qualifies the sampled allocation estimate only in that window.
- Paired differences in L and Q, separately divided by the larger absolute
  value in the pair, at most 1%.

Retain numerical safety and geometric timestep gates: relative volume error
at most 1e-10; upward accepted-step energy changes at most 1e-12 of initial
energy; minimum triangle quality at least 0.05; projected absolute volume
rate at most 1e-10; volume-constraint Gram condition at most 1e8. Also retain
the pinned solver's minimum area/R0^2=1e-10 and minimum edge/R0=1e-8 guards,
checking their saved accepted-step diagnostics. Check finite
arrays, exact shared initial coordinates/topology, common clocks, accepted
interval consistency, endpoint and sample-index equality, and absence of
shape clipping or topology changes. The ratio of baseline to refined mean
actual step must be at least 1.5, preventing nominal step ceilings from
concealing identical adaptive clocks.

Over every common snapshot, require maximum contact-area discrepancy divided
by the unchanged Young target area at most 0.001, and maximum rigidly aligned
vertex RMS divided by R0=(3V/(4*pi))^(1/3) at most 0.001. Report invariant
arc-length rim moments, plane residuals, circle fits and whole-polygon radial
ranges from [the corrected observation utility](../embryo/mesh_observables.py).
Do not reuse the old equal-node covariance ratio as physical roundness.

Recompute source velocities at the endpoints and source dissipation at all
common clocks (absolute error at most 1e-10), positive orthogonal dissipation
components (relative closure at most 1e-10), and identical-polygon edge
subdivision (wire discrepancy at most 1e-10, circle discrepancy at most 1e-8).
Interpret directional fractions only if both paths pass their accounting,
coverage, numerical and paired-clock checks. Carry over the diagnosis's
conditional descriptors and their caveat: tangential motion is compatible
with mesh redistribution, not proof of a pure reparameterization artifact.

## Audit, preservation and stopping rule

Freeze this design, configuration, source and tests before running. Pin the
baseline, original protocol/review/independent embedding audit, diagnostic
review and mechanics snapshot. Operational errors and partial output must
remain visible; an incomplete run cannot pass.

An independent reader, importing no project mechanics code and integrating
no trajectory, checks literal forces, weighted constrained velocities,
volumes, energies, geometric observations, late budgets and paired decisions.
It checks all **121 new saved meshes** for nonlocal triangle intersections,
with the original length and intersection-area tolerances 1e-10*R0 and
1e-10*R0^2. Reuse the baseline's embedding check only through unchanged hashes.
This covers saved checkpoints, not every unsaved accepted state.

Passing supports timestep agreement in the specified dissipation and geometry
readouts on this preparation and horizon. It does not establish convergence
order, equilibrium, mesh convergence, changing contacts, or experimental
mechanical calibration. **The original pilot's failed qualification remains
unchanged**, including its coarse-mesh energy-span failure. No developmental
integration is authorized by this numerical test. One new trajectory and one
independent audit close the registered comparison, whether it passes or fails.

Implementation: [bounded runner](../benchmarks/vertex_timestep_refinement.py).
Inputs: [configuration](vertex_timestep_refinement_config.json).
Data are stored under the user's data4 output directory in
`benchmarks/free-vertex-timestep-refinement-v1`.

## Result: the smaller timestep pair passes the rate check

The one new dt=0.005 trajectory reaches t=60. Execution and source analysis
take **130.54 seconds** with one CPU worker and one BLAS thread. Its 12,046
accepted steps have **zero rejected attempts**; the reused dt=0.01 path has
6,084 accepted steps and no rejected attempts. Their mean actual-step ratio
is **1.97995**, so the two nominal ceilings produce distinct numerical clocks.
All **65 focused tests** pass (27 new workflow tests and 38 existing geometry
and energy-accounting tests).

The primary late-window results are:

| Quantity, t=50–60 | Reused dt=0.01 | New dt=0.005 |
| --- | ---: | ---: |
| Measured energy loss L | 0.001225632015 | 0.001225632114 |
| Accepted-clock start-rate integral Q | 0.001225667153 | 0.001225649683 |
| Energy-budget defect, absolute difference / max(L,Q) | 0.002867% | 0.001433% |
| Sampled-versus-accepted integral discrepancy | 0.005359% | 0.002444% |
| Conditional tangential dissipation fraction | 99.966100% | 99.966065% |

Paired late energy losses differ by **0.00000807%**, and integrated
dissipation by **0.001425%**, both below the registered 1% limit. Halving the
timestep roughly halves the energy-budget residual. This is consistent with
the expected improvement of the start-rate quadrature; two timesteps on one
preparation do not establish a convergence order. The full t=0–60 budget
defects, reported descriptively, also decrease from 0.08804% to 0.04400%.

Every numerical safety and paired geometry check passes. The maximum
contact-area discrepancy over all common clocks is **2.1534e-6 of the Young
target**, and the maximum rigidly aligned vertex RMS is **5.8467e-6 R0**,
both below their 0.001 limits. Relative volume error is at most 4.45e-16,
minimum triangle quality at least 0.2214, and maximum projected volume rate
below 7e-15. The saved initial coordinates and all topology arrays match the
reference exactly; the mechanics equations and target volumes are unchanged.

The corrected rim observations agree as well: final wire-moment ratios are
1.00289187 and 1.00289196, while whole-polygon radial ratios (r_max/r_min)
are 1.00770983 and 1.00770995. These are geometric descriptors, not fitted
ellipse axes.
Both paths now satisfy the conditions for **compatible with mesh
redistribution** in this new pair: late dissipation is mostly tangential while
the measured contact area and rim descriptors vary little. That remains a
bounded interpretation of the chosen discrete directions, not proof that
every change in the free surface is a mesh artifact.

![Late budgets, position discrepancy and invariant rim shape for the two clocks](images/vertex-timestep-refinement.png)

## Independent audit and decision

The unchanged, pre-outcome independent reader passes on its **first attempt**,
with no discrepancies, in 23.82 seconds. It independently recomputes both
paths' 242 saved mesh-time records, checks the accepted-clock budgets and
paired decisions, and finds **no nonlocal intersections at all 121 new saved
checkpoints**. The baseline embedding evidence is reused through its verified
hash chain. There are no additional mechanical trajectories or physical
equilibrium solves. The checks cover saved common clocks, not every unsaved
intermediate mesh.

**The focused timestep comparison passes.** It removes the rate-level concern
for the dt=0.01/0.005 pair on this preparation and horizon. The older
dt=0.02/0.01 comparison still fails, and no older flag is changed. The original
eight-path mechanics pilot remains unqualified, including its coarse-mesh
late-energy-span failure and its originally registered node-based shape
failure. This result alone does not permit developmental integration or
experimental shape claims. The next mechanics decision must address the
remaining spatial-mesh and settling limitations before generalizing this
reference to multiple cells or changing contacts; another clock refinement
is not required by this passing comparison.

Frozen design, sources, raw trajectory, derived arrays and audit receipts are
in [the data4 study directory](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/free-vertex-timestep-refinement-v1).
See [the source review](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/free-vertex-timestep-refinement-v1/analysis/review.json)
and [the independent review](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/free-vertex-timestep-refinement-v1/analysis/independent_review.json).
The source protocol SHA-256 is
`91ad1c442880973fb24ed90f7e7855d9577dd460604e5871be2b53835f4cc639`.
