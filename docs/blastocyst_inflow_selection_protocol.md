# Can unequal inflow select a cavity when exchange is as slow as the embryo movies imply?

**Registered transfer study, 3 December 2026.** Study name `blastocyst-inflow-selection-v1`. The original draft is preserved separately. The operational rules below take precedence over informal interpretations.

## Why

- My [desk estimate from the embryo movies](../reviews/2026-12-03-claude-conductance-bound.md) puts a pocket's outlet conductance at 4 × 10⁻⁵ to 3 × 10⁻² of the network's assumed port value. The network forms one cavity only at 0.18 of that value or more.
- In the measured e2 interval, B gained about three times what A lost. Net pocket volumes alone cannot identify a direct transfer fraction or the individual external supplies.
- Every cavity result so far selects by exchange between pockets. No study has asked what the network does when exchange is held within the conditional movie-derived range and pockets differ in how fast they fill.

This study asks that. It tests whether any of four simple inflow rules gives a dominant pocket within a developmental time, and whether the result looks like e2.

## What is fixed

- **Network:** the seven saved 64-cell histories and the published power-network equations (`benchmarks/blastocyst_power_network.py`, not edited). Uniform tension. The registered +1% contact-area seed in starting volumes.
- **Conductance:** ports and backbone are scaled together by a factor s, as in my conductance ladder. Four levels span the embryo bracket: **3 × 10⁻², 3 × 10⁻³ (primary), 3 × 10⁻⁴ and 4 × 10⁻⁵**. These correspond to driving pressures of about 10, 100, 1,000 Pa and the bottom of the bracket.
- **Time:** 6.67 minutes per model unit, the convention of the e2 studies. The horizon is **T = 90** (10 hours). Readouts are also taken at T = 36 (4 hours).
- **Pressure limit:** pumping stalls as pressure rises, with stall pressure 8 and a 16-fold water limit, as in my [contact-opening study](blastocyst_contact_opening_shell_assessment.md). This is the setting under which a pocket pulled ahead there.

## What varies: the inflow rule

Each pocket's inflow is (pump rate) × (strength aᵢ) × (wall area) × (stall factor).

| Rule | Strength aᵢ of a pocket on the contact between cells j and k | Stall |
|---|---|---|
| I0 control | 1 | off |
| I1 uniform | 1 | on |
| I2 cell heterogeneity | mean of the two cells' strengths; each cell's strength is log-normal with mean 1 and coefficient of variation 0.3 | on |
| I3 outer-enriched | mean of the two cells' strengths; 1 for outer cells, 0.25 for inner cells | on |
| I4 inner-enriched (sign control) | as I3 with the two values exchanged | on |

**Pump rate, two levels.**
- **×1:** the published value, 0.015 per unit area per unit time. In the e2 units this is 0.0225 µm/min.
- **×13:** matched to the embryo. Pocket B in e2 gained 0.26–0.35 µm/min per unit wall area, which is 11 to 15 times the published value.

**Runs.**
- **Arm A:** 7 histories × 4 conductances × 5 rules × 2 pump rates = 280 runs. I2 uses one fixed strength draw per history.
- **Arm B (ensemble):** rule I2 at the primary conductance, both pump rates, 16 strength draws per history = 224 runs.

Not included: a per-cell supply shared between that cell's pockets, pockets merging when they touch, and any tension feedback. Each would be a separate study.

## Outcomes

For every run, at T = 36 and T = 90:
- **Largest share** of total water, and whether the published dominance rule is met (one pocket at 80% or more for three consecutive samples, with total water at least half the start).
- **Leader identity:** whether the largest pocket is the one that started largest.
- **Transfer fraction:** of the leader's volume gain since the start, the part that arrived through its ports. The rest is its own inflow. Use 0.32 as the e2 net loss/gain comparator. It is a physical upper bound on direct A-to-B transfer only under additional assumptions about losses and sources.
- **Coexistence:** the number of pockets holding at least 25% of the leader's volume. e2 supplied a long paired track. In e4 the longer forecast lost A at the imaging boundary, so late coexistence was unmeasurable.
- **Rank correlations** of final volume with starting volume and with strength aᵢ.
- **Leader eccentricity** against the median of all contacts.

## Qualification

- **Reduction gate:** with s = 1, rule I0 and pump ×1, each history must reproduce the published result (same winner, share within 10⁻⁵).
- **Per run:** water budget closed to 10⁻⁷ relative, coarse and fine clocks agreeing on the largest share within 0.005 and on leader identity.
- Unqualified runs are reported and excluded. A forecast is void if more than 5% of the runs it needs are unqualified. No rerun with changed settings.

## Forecasts

The following nine probabilities are frozen before new outcome runs.

| | Forecast | p | Reasoning |
|---|---|---:|---|
| K1 | I0 at s ≤ 3 × 10⁻³, pump ×1: largest share below 2% at T = 90 in all 21 runs | 0.85 | No selection mechanism and almost no exchange. |
| K2 | I1 at the primary conductance, pump ×1: no dominance by T = 90 in at least 6 of 7 histories | 0.80 | With the slow pump the water limit is not reached in 90 units. |
| K3 | I1 at the primary conductance, pump ×13: dominance by T = 90 in at most 1 of 7 histories | 0.65 | In my earlier run a pocket separated by pumping alone but slowly. Thirteen times the pump may or may not be enough. |
| K4 | Across all 280 arm A runs, no combination of rule, pump and conductance gives dominance by T = 90 in 4 or more of 7 histories | 0.55 | Losing pockets have no fast way to empty. I am close to even on this. |
| K5 | Transfer fraction below 0.32 in every arm A run at s ≤ 3 × 10⁻³ | 0.80 | Exchange is slow at these conductances. |
| K6 | Coexistence: at T = 36, at least two pockets hold 25% of the leader's volume in every run at the primary conductance | 0.80 | Follows from slow exchange. |
| K7 | Arm B: the leader at T = 90 is among the three pockets with the highest strength in at least 75% of runs, at pump ×13 | 0.70 | A 30% spread in strength outweighs a 1% seed in size. |
| K8 | Arm B: the leader is not the pocket that started largest in at least 75% of runs, at pump ×13 | 0.80 | Same reasoning. Close to forced; included to document it. |
| K9 | I3: leader eccentricity above the all-contact median in 7 of 7 histories at the primary conductance and pump ×13; I4: below it in at least 6 of 7 | 0.75 | A sign check on the rule, not evidence about embryos. |

Scoring is by Brier score over forecasts that are not void.

## What each outcome would mean

- **K4 holds (no condition gives dominance in a majority).** At the embryo's conductance neither exchange nor unequal inflow gives one cavity in ten hours. The model would then lack whatever removes the losing pockets. The most direct candidate is geometric: pockets that grow to cell size touch and merge, which this network cannot represent.
- **K4 fails.** Some inflow rule gives a cavity without fast exchange. That rule, with its conductance and pump rate, becomes the candidate mechanism, and its transfer fraction and coexistence readouts can be compared with e2.
- **K5 or K6 fails.** Exchange matters more at these conductances than my estimate implies, and the bracket's upper end should be looked at again.
- **K7 and K8 hold.** Under heterogeneity the winner is set by cell pump strength, not starting size. A smaller pocket overtaking a larger one, as in e2, is then the expected case and not an anomaly.

## Limits

- **The unit convention carries the whole comparison.** Conductance fractions, the 10-hour horizon and the ×13 pump rate all use 10 µm, 50 Pa and 6.67 minutes per model unit. The network's pocket volumes are not in geometric units, so these mappings are approximate for the 64-cell network.
- **The strength rules are invented.** No measurement gives the spread of pumping between cells or its difference between inner and outer cells. I3 reflects the general fact that outer cells are the polarized, transporting layer; the value 0.25 is arbitrary.
- **K8 and K9 are near-forced** by the rules and say little on their own.
- **The e2 comparison is not blind.** The transfer fraction and coexistence of e2 are already known. Agreement would be a consistency check.
- **The stall setting is taken from the one condition that worked before.** Other limits are not explored.
- **Uniform tension and a fixed geometry.** Cells do not move, divide or deform.

## Build notes

- A new runner would reuse the port-flux and stall functions of `benchmarks/blastocyst_contact_opening_shell.py` with the opening exponent set to zero, and add the per-pocket strength and the pump scale. Neither existing runner would be edited.
- To confirm at build: that scaling ports and backbone together reproduces my ladder at s = 1 and s = 0.1; which cells count as outer (the saved inner-cell mask); and the cost, which I expect to be minutes on four workers.
- Pins at registration: this protocol, the new runner, the two runners it imports, the power-network module and the seven history checkpoints.


## Locked execution and scoring details

Seven histories are the independent units. Arm A uses draw 0. Arm B uses draws 1 through 16 paired across the two strengths with seed 20261204 + 1000 times the zero-based history index + draw. The inner mask comes from the reconstructed 64-cell contacts with zero exterior-wall area. Use four scale factors as conditional scenarios. The 13-fold coefficient is inspired by e2 net growth and is not a measured cell-specific water supply. I3 and I4 change the average pump strength as well as its spatial distribution.

Each clock integrates both the volume and its cumulative local source for every pocket. The efficient implementation eliminates the fixed channel nodes once and solves the block-triangular Newton system exactly. Check the eliminated flux against the full vertex solve and compare a fine run on h1301 against the original full-vertex solver (I2, primary scale, strong pump, draw 0). Keep the original two BDF tolerances and 0.2 sampling interval. Validate the historical 1× and 0.1× reductions before unblinding the panel. Pin code, original checkpoints and prepared arrays. Prepared arrays may be reused only after hash verification.

Require both clocks to agree on leader and sustained-dominance call at both times, positive volumes, water error below 1e-7 and an absolute share difference below 0.005. A run with a close but different leader is unqualified. Dominance requires three samples for the same pocket within the relevant window. Use midranks for tied concentrations or strengths. K4 is a majority criterion, not a claim of zero individual hits. K5 uses the signed net transfer divided by the final leader's net gain at time 90, not gross flux. Count undefined transfer fractions as missing for its 5% void rule. K9 uses strict inequalities. Also report how often the same dominant pocket remains above 80% at the readout and water has at least doubled, each arm's water growth, and late per-history results. No holdout imaging outcomes are opened or fitted. The prior tissue-shape study already exposed some uniform controls.
