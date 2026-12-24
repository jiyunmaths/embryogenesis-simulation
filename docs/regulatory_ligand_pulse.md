# Temporary ligand-reception cue on a fixed network

## Question fixed before execution

The equal-reception formation assay suppressed the tested tiny seeds. Here we
ask whether a finite, temporary reception difference establishes opposing G/N
profiles, and whether those profiles remain after the imposed bias ends.
This is a theoretical test in model units. It does not fit or validate an
experimental identity readout. The [protocol](regulatory_ligand_pulse_protocol.json)
fixes the design, limits and bounded execution budget before outcomes are read.

## Intervention and matched controls

Use the unchanged De Mot intracellular equations and full dynamic ligand law
from the [parent formation assay](regulatory_network_formation.md). Sixteen
identical cells start with G=N=0, R=2.8, E=0.25 and ligand concentration 0.066.
Compare the unit-capacity ring (edge conductance 0.0825) with one evolving shared
pool of total capacity 16. Both retain secretion and degradation; neither uses
quasi-steady ligand. These are engineered symmetric preparations, not histories.

The signal read by cell i is

$$
S_i(t)=[1+a(t)(-1)^i]F_i(t).
$$

The receptor bias amplitude is a=+0.03 or -0.03 during time 0–10. At exactly
time 10 each biased trajectory forks into a withdrawn arm (a=0) and a maintained
arm (a unchanged). An additional no-cue arm uses a=0 throughout, with the same
numerical restart. In the shared pool all F_i are the same dynamic concentration.
In the ring they are effective cell-associated ligand pools, not resolved
extracellular FGF. The alternating profile is an imposed differential-exposure
proxy. It does not demonstrate spontaneous symmetry breaking or predict a
50:50 fate ratio. No physical field, marker values or ligand amounts are reset.
Both cumulative secretion/loss budgets cross the switch unchanged. Cells do
not move, grow or divide, and no continuous noise is added.

## Outcomes and interpretation

At t=10 and throughout the final window 80–100, require both G and N ranges
divided by their invariant upper bounds to exceed 0.001 and their across-cell
centered covariance to be negative. Report continuous ranges, alternating
projections, ligand and perceived-signal ranges as well as threshold outcomes.

Call a withdrawn split **retained** only if it is resolved at withdrawal and
throughout the final window, with both G/N alternating projections keeping
their time-10 signs. A split that becomes resolved only later is **delayed
cue-triggered formation**, not retention. Loss of a resolved time-10 split is
reported separately from failure to establish it. A maintained-control time-10
sample is a checkpoint, not a withdrawal. These are finite-window statements;
no asymptotic attractor, autonomous identity or inheritance is inferred.

Equal reception coefficients after withdrawal need not produce equal inputs:
local ligand pools can remain different through endogenous secretion and
transport. Report this explicitly when interpreting local retention. Maintained
bias in the shared pool should reproduce the already accepted two-cell source
paths, lifted into two alternating groups. This is an algebraic positive
control, not an independent replicate or a new experimental comparison.

## Numerical qualification and execution

Radau/BDF at the parent's original/tighter tolerances give four variants;
tighter Radau is primary. Use maximum step 0.25, uniform observations every
0.25, exact integration stop/restart at 10, and retain accepted internal states.
Two single-thread workers execute 24 prefixes and 40 suffixes: **64 segment
integrations representing 40 complete trajectories**. Do not independently
recompute shared prefixes. No root searches or parameter fitting are allowed.

Test the exposure RHS against independent equations, its analytic Jacobian by
complex steps, unchanged ligand budgets, exact fork continuity and rotational
sign symmetry. Check physical boxes and amount balance on internal and sampled
states, four-variant path/log agreement, symmetric no-cue paths, cue rotation,
common no-cue trajectories and shared-pool replay of both source signs. A
separate saved-array audit reconstructs equations and outcome rules without
importing the new assay analysis. Register and archive source hashes before
execution. Keep the parent source unchanged and preserve failed checks.

No dose, duration or graph sweep follows automatically if the pulse fails.
Growth and division require a separate decision after this bounded result.

```bash
python -m embryo.ligand_pulse --execute --output /path/to/new/immutable/output
```
