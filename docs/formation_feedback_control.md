# What feedback contributes to partial regulatory differentiation

This bounded comparison follows the formed-profile challenge. It asks whether
state-dependent ligand production and intracellular G/N self-activation affect
formation at the unchanged reference progenitor. It does not increase noise,
change transport, extend the observation window, fit a desired fraction or
add a biological identity label. The
[registration](formation_feedback_control_protocol.json) precedes execution.

All 24 original preparations start at the same homogeneous root in one shared,
finite ligand environment. Use the original Omega100 fluctuations through time
100, then no fluctuations through 200. All G/N/R/E and ligand variables evolve.
The three arms are:

1. **Intact:** unchanged production functions.
2. **Constant source:** replace only q(N) by its progenitor value q(N*).
   Ligand still obeys production minus turnover; it is not clamped.
3. **Constant self-activation:** replace only the G and N Hill self-activation
   terms in their production numerators by their progenitor values. Keep
   cross-inhibition, ERK regulation, receptor dynamics and q(N) unchanged.

Every arm has exactly the same production at the initial root. Away from it,
interventions change production functions and therefore both deterministic drift
and production-plus-loss Langevin amplitudes. These are mathematical feedback
interventions, not isolated network-topology changes or experimental knockouts.
The original gene bounds normalize every arm; no gene activity is clipped at
those bounds. Negative gene states and ERK outside [0,1] are projected with
corrections recorded and checked against the original limits.

Use h=0.000625 and 2h=0.00125. Draw each original coarse Gaussian increment xi
from its unchanged parent PCG64 stream. With an independently registered bridge
increment zeta, fine increments are (xi+zeta)/sqrt(2) and (xi-zeta)/sqrt(2).
Coarse integration uses xi directly, avoiding resumming bridge roundoff.
All three arms share the draws. The intact coarse arm must bitwise reproduce
the original fine shared/Omega100/homogeneous arm, including fields, averages,
secretion/loss counters and projection totals. No new seeds are selected after
outcomes.

Report all N/G/coactive/Other fractions and continuous profiles on ten-unit
means ending at 100, 150 and 200. Opposing means at least two cells in each
strict N and G band; retained means opposing at all three observations. It
allows a coactive majority and does not mean complete lineage resolution.
Paired intact-minus-control retention contrasts use the fixed 0.25 effect floor
and two paired standard errors. All 24 preparations are the primary denominator.
Cells, arms, timesteps and solver variants are nested controls, not new histories.

Stochastic trajectory qualification uses aggregate band-fraction discrepancy
at most 0.03, normalized mean-G/N discrepancy at most 0.03, retained-fraction
discrepancy at most 0.125 (three of 24), and identical paired-effect decisions.
Every individual cell-band and retained-preparation disagreement is saved;
passing aggregate checks does not establish identical stochastic trajectories.
Budget, projection, physicality and uniform-pool gates retain their original
limits. No gate is relaxed after results.

Numerical validation separately uses the first two existing parent initial
profiles at amplitude index two (alpha0.75), without noise, in all three arms.
These off-root states exercise the modified dynamics. They are not another
scientific formation condition or new heterogeneity draw. Full BDF/Radau
trajectories and continuous marker/budget quadratures are compared with both
Euler steps; modified off-root RHS/Jacobians are also tested independently.
Root equivalence is checked separately, rather than using a trivial stationary
reference as the only validation.

Stop after this one three-arm study. Preserve any failed numerical gate and
all inconclusive effects. A control's loss of patterning is evidence about
this circuit and fluctuation regime; it does not establish physiological noise,
experimental cell identities, autonomous memory or differentiation from a
zygote. No reserved experimental outcomes are opened.
