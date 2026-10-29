# Extracellular amount bookkeeping: scoped qualification

**The amount kernel passes the registered numerical tests for changing volumes,
conservative remapping and division.** It reproduces the accepted frozen N/G/F
model, preserves the declared molecule and cell-capacity budgets, and converges
at second order under prescribed geometric forcing. This is a numerical result;
it does not establish a new developmental mechanism or qualify a physical
extracellular reconstruction from cell phase fields.

## Implemented behavior

The reusable [CPU kernel](../embryo/extracellular_amount.py) stores V*N, V*G and
E*F. Concentrations are recovered using current positive cell/extracellular
volumes. Changing volume alone therefore dilutes or concentrates molecules
without creating them. Secretion q and uptake U remain attached to cells rather
than automatically scaling with extracellular space.

Field remaps transfer amounts through a declared nonnegative matrix with columns
summing to one. Division partitions intracellular amounts, cell volume, q and U
between daughters, and separately partitions extracellular capacity and ligand.
The cell and space fractions can differ. Both daughters initially retain the
mother's concentrations without added noise. A new exchange graph is required
from the caller; the kernel does not invent anatomical connections. Cell removal
preserves extracellular ligand while deleting the removed cell's source and
uptake. Invalid capacities, maps and partition fractions are rejected.

Intracellular dilution during volume changes and conservative q/U inheritance
are explicit modeling choices. Their numerical consistency does not establish
how receptor synthesis, intracellular regulation or membrane area behave in
an embryo. The previous clearance-split uncertainty remains.

## Frozen recovery

Ninety focused tests pass. The [registered qualification](extracellular_amount.md)
replays 54 accepted source paths: first removal in each high/low/mixed class,
three clearance splits, three existing histories and both source clocks. Every
path runs for the full original 240 units with independent Radau/BDF solves.
All full-path checks and final profile labels agree with the accepted model.
These are 27 paired source-clock comparisons nested in three histories, not
new embryos or new scientific replication.

Maximum concentration log discrepancy against the saved frozen paths is
**1.27e-09** (limit 1e-5). New solver discrepancy is
6.71e-10; source-clock discrepancy is 2.82e-06
(limit 0.01). This qualifies the coordinate change on the selected paths, not
every parameter regime or possible biological trajectory.

## Conservation and independent references

| Check | Largest error | Registered limit |
| --- | ---: | ---: |
| Direct kernel versus exact diffusion references | 6.42e-11 relative | 1e-8 |
| Total ligand drift, closed exchange | 1.48e-15 relative | 1e-10 |
| Remap/division budgets, including V/E/q/U | 1.62e-16 relative | 1e-10 |
| Saved amount versus concentration-coordinate references | 2.41e-10 max log | 1e-7 |
| Independently integrated concentration reference | 2.69e-12 max log | 1e-7 |
| Smooth source-minus-loss amount budget | 5.69e-16 relative | 1e-10 |

The four analytical cases cover expanding, fixed and contracting extracellular
capacities, plus a change in graph support. All use exact matrix-exponential
references. The coupled reference adds changing cell volumes, separate secretion/
uptake, a nontrivial field remap and unequal division. The independent
concentration equations explicitly include both intracellular and extracellular
dilution. Source, bulk-loss and uptake integrals independently close the smooth
ligand budget; discrete events conserve the registered amounts.

The [audit notes](../archive/study-reviews/2026-10-28-extracellular-amount/review_notes.md)
record two corrections: a 2.78e-17 amount/concentration representation roundtrip
was checked by reproducing its exact arithmetic, and a separate registered
supplement executed the kernel itself against analytical references initially
generated with a direct matrix RHS. No simulation output, reference forcing,
horizon or registered gate was changed.

## Accuracy of geometry coupling

The reference stepper evaluates prescribed geometry at each interval's midpoint
and integrates the stiff amount equations with Radau. It lands exactly on remap
and division events. This tests the chemical response to supplied geometry;
it is not a mechanics solver or a time-accuracy guarantee for a future coupled
phase-field update.

| Geometry timestep | Maximum sampled concentration log error | Improvement from halving timestep |
| --- | ---: | ---: |
| 0.1 | 0.00149721 | — |
| 0.05 | 0.000380063 | 3.939 |
| 0.025 | 9.53845e-05 | 3.985 |
| 0.0125 | 2.38693e-05 | 3.996 |

The three ratios are approximately four, meeting the registered second-order
screen. The finest error is **2.39e-05**, below the 0.001 limit.
The coarsest step does not meet that absolute target; the accepted statement is
convergence and the finest-step result on this reference problem, not acceptance
of every listed timestep for development.

## Scope and next step

The main run took 28.9 seconds and the direct-kernel supplement
6.3 seconds on CPU. Outputs occupy 4.4 MB on data4.
The separate [saved-data review](../archive/study-reviews/2026-10-28-extracellular-amount/review.py)
checks 91 array files, including event records, source/input hashes, analytical
formulas, final labels, independent concentration dynamics and every declared
event budget. The live GPU code and developmental defaults remain unchanged.

The next bounded task is to supply an existing simulated geometry trajectory to
this kernel, with a declared extracellular-capacity/contact-route proxy and
explicit transfers at divisions. Compare that prescribed replay with frozen
geometry and refine the replay clock before enabling chemical feedback onto
mechanics. Numerical conservation alone does not validate extracellular porosity,
fluid channels, advection, cavity transport or spatial accuracy of remapping.
Those physical closures and the clearance split remain explicit uncertainties.

[Machine-readable assessment](extracellular_amount_assessment.json) and
[full review](../archive/study-reviews/2026-10-28-extracellular-amount/review.json)
contain the acceptance scope and provenance.
