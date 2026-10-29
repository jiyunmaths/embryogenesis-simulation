# Regulatory replay through recorded 16-to-32 division

**The conservation and independent-reference checks pass, but the moving replay
does not pass qualification.** Both patterned-start midpoint runs miss the finest
step accuracy target. Both starting states fail the 0.3-versus-0.6 snapshot
sensitivity screen. These failures identify what must be resolved before using
this replay to make a developmental claim.

## What was tested

The [registered design](extracellular_geometry_replay.md) uses the first 12 units
of the accepted zero-noise inheritance pilot in history 1101, starting at physical
time 258. It reuses two integration clocks of that one history and transplants
near-uniform or patterned N/G/F chemistry from the accepted frozen preparation.
The prior regulatory study's excluded comparisons remain excluded; only its
qualified formation states are used. All selected geometry/chemical arrays match
the hashes in their original independent reviews.

One extracellular compartment per living cell has E=0.1 V. The old conductance
proxy and extended exchange scale are retained, with theta=0.5 bulk clearance.
Secretion and uptake capacities follow cells and partition at division. The
offline reconstruction interpolates extensive geometry in eventual-daughter
coordinates, aggregates unborn daughters into mothers, and uses exact event
volume anchors. Event contact graphs were not saved; their interpolation is
an assumption, not a measurement of extracellular anatomy.

A division-only control freezes the initial extensive geometry while executing
the same division schedule. Identical daughters must reproduce frozen 16-cell
chemistry. A second moving reference doubles saved snapshot spacing while
retaining exact event anchors. Four CPU workers completed ten bounded jobs;
no GPU development was rerun, and no new independent history was added.

## Numerical evidence

Ninety-five focused software tests pass. Twenty continuous Radau/BDF references,
32 midpoint-step paths and four frozen-16 references are saved. The independent
audit implements the concentration equations and dilution directly, integrates
ligand secretion/bulk-loss/uptake budgets, checks every event and reconstructs
geometry separately without importing the production modules.

| Check | Maximum error | Limit | Result |
| --- | ---: | ---: | --- |
| Radau versus BDF references | 1.57e-07 max log | 1e-5 | Pass |
| Independent concentration implementation | 2.14e-08 max log | 1e-5 | Pass |
| Smooth ligand source-minus-loss budget | 2.25e-14 relative | 1e-8 | Pass |
| Event molecule budgets | 5.15e-16 relative | 1e-10 | Pass |
| Division-only versus frozen 16 compartments | 2.4e-10 max log | 1e-5 | Pass |

The amount-transfer checks also preserve q/U and cell/extracellular capacity.
Birth concentration differences are at roundoff (4.44e-16 max log).
The reference-model bookkeeping therefore survives the recorded division schedule;
this does not validate the inferred birth contacts or a biological inheritance law.

| Starting chemistry | Geometry source clock | dt=0.15 | dt=0.075 | dt=0.0375 | dt=0.01875 | Finest <0.001 |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| Near-uniform start | fine | 0.0127503 | 0.00377258 | 0.00112074 | 0.000326359 | Pass |
| Near-uniform start | refined | 0.0132512 | 0.00390796 | 0.00115955 | 0.000337736 | Pass |
| Patterned start | fine | 0.0192355 | 0.00968067 | 0.00394976 | 0.00121266 | **Fail** |
| Patterned start | refined | 0.0193252 | 0.00981113 | 0.0040945 | 0.00132077 | **Fail** |

Errors decrease with refinement, but the patterned-start finest errors exceed
the registered target. No timestep or tolerance was changed after these results.
Division-only errors are near solver/roundoff limits, so a convergence order
cannot be estimated from those controls. All ratios are retained in the JSON.

| Comparison | Preparation | Maximum log difference | Result |
| --- | --- | ---: | --- |
| source clock | Near-uniform start moving | 0.00787315 | Pass |
| source clock | Near-uniform start division only | 3.41827e-12 | Pass |
| snapshot | Near-uniform start  | 0.0883381 | **Fail** |
| source clock | Patterned start moving | 0.00194933 | Pass |
| source clock | Patterned start division only | 1.88738e-15 | Pass |
| snapshot | Patterned start  | 0.0326365 | **Fail** |

The limit is 0.01 for these comparisons. Agreement between the two original
mechanics clocks does not resolve the sparse-recording uncertainty: the 0.3
versus 0.6 sensitivity is larger than that screen allows. This does not prove
the 0.3 reconstruction is wrong; it means this experiment has not established
insensitivity to how the recorded geometry is reconstructed. Even passing a
downsampling check would not validate sub-0.3 behavior.

![Numerical qualification screens](images/extracellular-geometry-replay.png)

## Descriptive behavior, not an accepted developmental result

| Starting chemistry | Refined-source replay | Final N-high / G-high / intermediate | Final SD(log N) |
| --- | --- | ---: | ---: |
| Near-uniform start | moving | 16 / 16 / 0 | 2.9298 |
| Near-uniform start | division only | 18 / 14 / 0 | 2.9166 |
| Near-uniform start | moving sparse | 16 / 16 / 0 | 2.9323 |
| Patterned start | moving | 18 / 14 / 0 | 3.1746 |
| Patterned start | division only | 18 / 14 / 0 | 3.0704 |
| Patterned start | moving sparse | 18 / 14 / 0 | 3.1746 |

These are observations at elapsed time 12 using the existing 0.2/0.8 profile
thresholds. They do not establish stable attractors or committed identities.
The JSON also reports 0.15/0.85 and 0.25/0.75 sensitivity and maternal-profile
comparisons. Initial profiles were transplanted onto a mature source geometry;
near-uniform here does not mean a zygote or biological progenitor population.
Differences between moving and division-only chemistry are exploratory until
the timestep and reconstruction failures are resolved. Counts and numerical
repeats do not increase the independent-history count beyond one.

## Decision and next test

Keep this study failed as a whole, while retaining its successful bookkeeping
checks. Before coupled regulatory/mechanical development, collect denser compact
geometry records through the existing cleavage window, including conductances
immediately before and after each division. Compare newly recorded spacings such
as 0.15 and 0.075 using the same declared reconstruction, chemical preparations,
clearance split and 12-unit horizon. Separately refine the midpoint chemical-
geometry step beyond 0.01875. Register that follow-up before execution; do not
repair the current result by relaxing gates or replacing its arrays.

The main replay took 112.6 seconds and the independent audit
69.6 seconds. Compact outputs occupy 12.0 MB
under the data4 output directory. This computation is complete; no further
simulation was launched. The physical extracellular closure remains a model
assumption even after future numerical refinement.

[Machine-readable assessment](extracellular_geometry_replay_assessment.json),
[saved-data audit](../archive/study-reviews/2026-10-28-extracellular-geometry-replay/review.json),
and [reproduction driver](../archive/study-reviews/2026-10-28-extracellular-geometry-replay/run.py).
