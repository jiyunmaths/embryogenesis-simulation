# Can unequal inflow select a cavity when exchange is as slow as the embryo movies imply?

**Status: DRAFT by a Claude session, 3 December 2026, at the user's request ("Draft it"). Built the same evening (see the build record at the end). Not registered, not run. Each of those steps needs its own go-ahead.** Proposed study name: `blastocyst-inflow-selection-v1`.

## Why

- My [desk estimate from the embryo movies](../reviews/2026-12-03-claude-conductance-bound.md) puts a pocket's outlet conductance at 4 × 10⁻⁵ to 3 × 10⁻² of the network's assumed port value. The network forms one cavity only at 0.18 of that value or more.
- In embryo e2 the winning pocket gained three times what the losing pocket lost. Most of its growth came from its own inflow.
- Every cavity result so far selects by exchange between pockets. No study has asked what the network does when exchange is held at the embryo's level and pockets differ in how fast they fill.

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
- **Transfer fraction:** of the leader's volume gain since the start, the part that arrived through its ports. The rest is its own inflow. In e2 this fraction is at most 0.32 for pocket B.
- **Coexistence:** the number of pockets holding at least 25% of the leader's volume. In e2 and e4 two pockets were visible together for an hour or more.
- **Rank correlations** of final volume with starting volume and with strength aᵢ.
- **Leader eccentricity** against the median of all contacts.

## Qualification

- **Reduction gate:** with s = 1, rule I0 and pump ×1, each history must reproduce the published result (same winner, share within 10⁻⁵).
- **Per run:** water budget closed to 10⁻⁷ relative, coarse and fine clocks agreeing on the largest share within 0.005 and on leader identity. A change of leader between clocks is tolerated when the top two shares differ by less than 0.01, and the run is then flagged as unresolved.
- Unqualified runs are reported and excluded. A forecast is void if more than 5% of the runs it needs are unqualified. No rerun with changed settings.

## Forecasts

To be frozen at registration.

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

- **K4 holds (no dominance anywhere).** At the embryo's conductance neither exchange nor unequal inflow gives one cavity in ten hours. The model would then lack whatever removes the losing pockets. The most direct candidate is geometric: pockets that grow to cell size touch and merge, which this network cannot represent.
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

## Build record (3 December 2026, 19:15 EST)

- **Runner:** `benchmarks/blastocyst_inflow_selection.py`. It imports the power-network module and my two earlier runners and edits none of them. **Tests:** `tests/test_blastocyst_inflow_selection.py`, 17 passing, all on a small synthetic network or synthetic rows.
- **Build checks, both reproductions of results already known:**
  - *Reduction gate* (s = 1, rule I0, pump ×1, T = 36): all seven histories reproduce the published winner, with share differences of 4 × 10⁻¹¹ to 3 × 10⁻⁶.
  - *Ladder check* (s = 0.1, rule I0, pump ×1, T = 36): all seven reproduce my conductance ladder, with share differences below 6 × 10⁻⁸. This confirms that scaling ports and backbone together is the same as the ladder's scaling.
- **What I have seen.** The two checks above, the cost of one condition (rule I1 at the primary conductance, whose outcome was not printed), and structural counts. I have seen no outcome of any registered condition.
- **What I already knew that bears on a forecast.** My ladder ran rule I0 at pump ×1 for s = 10⁻² and 10⁻³, and the largest share at T = 36 and T = 360 was 3% and 0.3%. K1 covers s ≤ 3 × 10⁻³ under the same rule, so it is close to a replication. I leave its probability at 0.85 and say so here.
- **Changes from the first draft**, made before any outcome:
  - The leader-identity gate tolerates a swap between near-tied pockets, as in my two earlier studies. Without this, runs where all pockets stay equal would fail on an arbitrary tie.
  - Water pumped into each pocket is integrated as part of the system, so the transfer fraction is exact to solver tolerance. A cheaper estimate from sampled values was off by 0.2% in a fast case and was dropped.
- **Details the draft left open:**
  - Outer cells are those outside the saved inner-cell mask. The histories have 10 to 14 inner cells of 64. Under rule I3, 175 to 200 pockets lie between two outer cells, 96 to 116 between an outer and an inner cell, and 29 to 44 between two inner cells.
  - Rule I2 uses strength draw 0 in arm A and draws 1 to 16 in arm B.
  - The transfer fraction is undefined when the leader has not grown, and such runs are skipped in K5.
  - Coexistence counts the leader itself, so K6 requires a count of at least 2.
  - K9 needs all 14 of its runs qualified. Every other forecast is void when more than 5% of its runs are unqualified.
  - The run starts by repeating the reduction gate on all seven histories and stops if any fails. It refuses to start twice.
- **Cost.** Rule I1 at the primary conductance took 83 s at pump ×1 and 4 s at pump ×13 for both clocks. I estimate one and a half to three hours on four workers for the full run. I have not timed it in full, and the machine was carrying another session's jobs during the checks.
- **Pins at registration:** this protocol, the runner, the three imported modules, the published v3 summary and the seven history checkpoints.
