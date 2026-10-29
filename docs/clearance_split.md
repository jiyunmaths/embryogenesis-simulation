# Registered frozen clearance-split test

Question: do mature removal outcomes survive intermediate mixtures of
extracellular loss and cell-associated uptake, when every mixture gives exactly
the same intact equations? The [physical model and literature](extracellular_clearance.md)
define both terms and the identification limit. This document, configuration,
source and focused tests are pinned before new outcomes are examined.

Use theta=0.25, 0.5 and 0.75. Here theta is the extracellular fraction of the
reference concentration loss; uptake capacity per living cell is
U=(1-theta) E_reference, and the extracellular loss rate is theta. All intact
sites have total loss rate one. Keep the original extracellular sites, routes,
capacities and ligand after cell removal; remove the selected cell's secretion,
uptake and intracellular variables. Vacant loss is theta, occupied loss one.
The full N/G/F equations remain active, with no type-dependent coefficients.

Reuse all twelve qualified mature removals (four high, four low, four mixed)
in each of histories 1101–1103, broader transport, tau_G=tau_F=0.1. Do not select
by prior recovery. The same formation states and sham references are valid
because the intact frozen vector field is unchanged for every theta.
Thirty-six selected contexts, three new mixtures and two source clocks give
216 paths and 108 paired comparisons, each integrated by Radau and BDF.
This is still three existing histories, not 108 independent histories.

Per family, replay one original deletion and the first fine-clock removal at
theta=0 and theta=1 against their previously accepted full trajectories.
Require maximum log discrepancy <1e-5 before continuing. This adds nine replay
paths and eighteen integrations, for 450 total integrations. The extreme-arm
results for all thirty-six contexts are reused with their reviewed hashes.

All other choices are inherited: 240 elapsed units, sampling 0.5, late window
24; rtol=1e-10, atol=1e-12; positive finite states; maximum sampled solver log
discrepancy <1e-5 and source-clock discrepancy <0.01, identical primary outcomes
and individual labels. Local stability requires endpoint residual <1e-6 and
maximum Jacobian real part <-1e-8. Continuous settling also requires late
max gene-log drift <0.001. Continuous recovery is joint log-expression distance
reduction >1e-4 at all four repeats, compared with the matched sham and
unchanged-survivor counterfactual. Preserve all three categorical threshold
bands and their sensitivity. No horizon extension, new pairs, parameter
retuning or gate relaxation after outcomes are seen.

Expectations: at fixed secretion, increasing theta lowers stationary signal.
It need not monotonically change self-consistent N/G states or recovery. Report
counts at the sampled mixtures without inferring a critical theta or a complete
bifurcation diagram. An outcome changing between samples brackets only that
sampled change, not necessarily a unique transition. Failure of a numerical gate
excludes that comparison without changing the scientific question.

The independent saved-data review reconstructs full RHS/Jacobians, both loss
budgets, initial conditions and cell mapping, checks replays, solver/source-clock
agreement, and recomputes categorical and continuous outcomes. Report by history,
with selective and mixed interventions distinguished. All data go to the new
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/clearance-split`
folder. Existing endpoints, sources and exclusions remain immutable. This does
not launch a moving developmental cohort or change the GPU backend.
