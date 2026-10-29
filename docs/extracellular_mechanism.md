# Extracellular routes, clearance and storage: registered separation

This bounded study follows the [retained-space result](retained_space_assessment.md).
The circuit is a frozen N/G/F comparator, not the live developmental GM model.
No new histories, stages, removal pairs, transport strengths or response times
are selected by the new outcomes. This document and configuration are pinned
before the new simulations run.

## Question and prediction

Deleting a cell and its extracellular compartment changes transport routes,
ligand-degrading capacity and transient ligand storage. Which changes explain
the earlier mature composition recoveries? A theoretical prediction is that,
**at fixed secretion**, retaining degradation at vacant sites lowers the
stationary signal received by every remaining cell relative to retaining the
same routes without vacant degradation. Nonlinear N/G responses need not be
monotone, so this does not itself predict composition recovery.

Let S denote occupied sites, V vacant sites, E the positive site capacities,
C the injection of living N into the full field, and K the symmetric conductance
Laplacian. With site-wise decay d,

$$
\tau_F M_E\dot F=M_E C N-H(d)F,
\qquad H(d)=\operatorname{diag}(E d)+\ell^2 K.
$$

Occupied sites have d=1. At stationary F the exact occupied-site equation is

$$
H_{\mathrm{eff}}F_S=M_{E,S}N,\qquad
H_{\mathrm{eff}}=H_{SS}-H_{SV}H_{VV}^{-1}H_{VS}.
$$

With d_V=0 this becomes M_{E,S}+ell² K_Kron, where

$$
K_{\mathrm{Kron}}=K_{SS}-K_{SV}K_{VV}^{-1}K_{VS}.
$$

K_Kron is a conservative graph Laplacian. Relative to simply deleting the
vacant nodes and their edges, it adds indirect connections through the vacancies.
Each vacancy component must connect to occupied sites. A disconnected,
nondegrading vacant component is outside this reduction's invertibility domain.

Increasing vacant decay from zero to one increases H_eff in the positive
semidefinite order. Its inverse response to nonnegative secretion decreases
entrywise. However, **the difference of reduced operators is not generally
diagonal**: eliminating a degrading site changes both effective exchange and
loss. The steady operator cannot be described as adding a pure diagonal sink
while holding its reduced edges fixed. The full-field decay intervention below
provides that controlled comparison instead.

At steady state, full retained decay gives sum_all(E F)=sum_live(E N);
no vacant decay gives sum_live(E F)=sum_live(E N). At very strong mixing,
F approaches sum_live(E N)/sum_all(E) with vacant degradation, and
sum_live(E N)/sum_live(E) without it. No numerical strong-mixing approximation
is used in the actual assays.

## Four matched models

| Arm | Extracellular sites | Routes | Vacant decay | Initial ligand |
| --- | --- | --- | --- | --- |
| D, existing deletion | 14 | induced surviving subgraph | none | surviving original F |
| R, existing retained | 16 | full original graph | 1 | all original F |
| Z, new zero vacant decay | 16 | identical to R | 0 | identical to R |
| K, new reduced routes | 14 | exact zero-sink Kron graph | none | identical to D |

R versus Z changes only degradation at the two vacant sites; no secretion,
capacity, conductance, intracellular state or initial F is otherwise changed.
D versus K changes only conductances among the fourteen retained field sites.
These are effective routes, not new anatomical cell contacts. Z and K have
**identical stationary equations for N/G and occupied F**, but different field
storage and transients: Kron elimination assumes vacant F adjusts instantly.
Different settled endpoints of Z and K would therefore indicate path/basin
selection, not a different stationary occupied-cell equation. Agreement of
endpoints would not prove equality of basins or finite-time dynamics.

## Bounded scope and gates

New dynamics: all previously qualified mature removals (high, low and mixed)
in the broader-transport, fast-response family of each history 1101–1103.
This is 12 pairs per history, 36 selected contexts, two new arms, two source
clocks and two solvers: 144 new population paths, plus three deletion replays.
The selective-only headline uses eight removals per history; mixed removals
remain in the full audit. These are nested interventions, not independent
histories or estimates of population success rates. Other response times and
early interventions are outside the new dynamical test.

Use the parent formation endpoints, stages, pairing, same-clock/same-solver
shams, 240-unit horizon, 0.5 sampling, 24-unit settling window, Radau/BDF
rtol=1e-10/atol=1e-12. Solver max log <1e-5; source-clock max log <0.01;
primary outcomes and cell labels must agree. Retain all three categorical
threshold bands and the existing threshold-free joint log-expression distance.
Continuous improvement requires settled endpoints and distance reduction >1e-4
at all four numerical repeats. Stationarity requires residual <1e-6, maximum
Jacobian real part <-1e-8 and late gene-log drift <0.001. One matched no-vacancy
replay per family must reproduce accepted deletion paths to max log <1e-5.
No failures are repaired by increasing horizons or changing parameters.

Analytical checks: evaluate both source-clock graphs for all 276 previously
qualified removal contexts (including timing repetitions, not 276 independent
networks). Verify exact full/reduced stationary responses, row sums, symmetry,
nonnegative effective edges, operator ordering, and the fixed-secretion signal
inequality. Report capacity loss, uniform-secretion attenuation, and route
changes. Pin the previous protocols, summaries, assessments and reviewed array
hashes; preserve the single inherited excluded early removal.

The saved-data review independently reconstructs RHS/Jacobians, endpoint
stability, amount accounting, initial-condition matching, categorical scores
and continuous distances, and checks same-stationary-model comparisons. Report
all outcomes, numerical exclusions and threshold sensitivities. Conclusions
apply to the chosen extracellular model; they do not establish physiological
ligand clearance or embryonic identity.
