# Calibrated nucleation on the live contact network: how many contacts open, and where?

Claude session, 6 December 2026. Drafted, built, registered and run in one go at the user's instruction ("work on it once the convergence result is in"; "draft code, register and run the code in one go"). Study `blastocyst-calibrated-nucleation-v1`. The registration time and file hashes are in `registration.json` in the output folder.

## Question

At the physical pressure scale, when the pump is strong enough to open cell contacts, how many contacts open, which ones, and what controls the number?

## Why this form

- **The [timestep-convergence study](blastocyst_live_cavity_timestep_convergence_assessment.md)** found that single cavity paths after t = 18 are not predictions, while the path up to t = 18 agrees for dt 0.25 and below in history 1314. So this test stays before t = 18 and is scored across five histories, not on one path.
- **The [calibration-inputs note](../reviews/2026-12-06-claude-calibration-inputs.md)** reduces nucleation to a comparison between the pump's stall pressure and a contact's opening pressure. For isolated contacts that is one forced inequality. It stops being forced once contacts are connected through the intercellular gap, because an opened pocket sits at low pressure and drains its neighbours. The unknown is how strong that coupling is.

## Model

**Geometry and gates are read from the live model, not changed.** `embryo/live_cavity.py` runs with the archived physics at dt 0.25 and uniform numerics up to t = 18. A read-only observer (added to the module for this study) records the contact network at t = 12, 15 and 17.75: contact areas, positions, shared edges and their lengths, the seal factor, the resource supply of each contact, and its identity contrast ρ.

**On each snapshot a quasi-static pressure network is solved,** in units of a reference opening pressure P_open,0 = 2γ sin θ / a₀:

- **Unopened contact i:** K_i (Π s_i − p_i) + Σ_j G_ij (p_j − p_i) = 0.
- **Opened contact o:** p_o = φ θ_o.
- **K_i = L_p A_i,** the membrane conductance, with L_p = 0.9 × 10⁻¹² m s⁻¹ Pa⁻¹ (measured embryo value).
- **G_ij = h³ w_ij / (12 η L_ij),** the gap conductance between two contacts that share an edge of length w_ij, a distance L_ij apart, for a gap of thickness h and water viscosity.
- **s_i = seal factor × supply_i,** the model's existing pump gate.
- **θ_i = 1 + 0.22 ρ_i,** the model's existing identity modulation of wall tension, applied to the opening pressure.
- **Π** is the pump stall pressure divided by P_open,0.
- **φ** is the pressure of an opened pocket as a fraction of its opening pressure. A pocket's Laplace pressure falls as it grows, so φ < 1.

**Π is ramped from zero.** A contact opens when p_i reaches θ_i. It then becomes a sink, and the ramp continues to Π = 25. The solver finds each opening exactly, as the next crossing of a solution that is linear in Π.

**Scan.** Gap thickness h = 5, 10, 20, 50, 100 and 200 nm; φ = 0.1 (primary), 0.5 and 1.0. Counts are reported at Π = 1.25, 1.5, 2, 4, 10 and 25.

**Physical ranges.** With the calibration note's values, Π runs from below 1 (mean-growth pump flux, any seed) to about 25 (peak pump flux, 2 µm seeds, low tension). The summary carries the full table. An open 50 nm gap is the literature's nominal intercellular space; a gap filled with adhesion molecules would conduct like a much thinner one.

## Gates

1. **Reproduction.** With the observer hook added, the module must still reproduce the archived dt 0.25 run on all 53 keys. If it does not, nothing is scored.
2. **Each snapshot qualifies** if it has at least 30 contacts, a connected contact graph and a seal factor of at least 0.99 (the network has no leak to the bath, which is only valid once sealed).
3. **Scoring needs at least four of the five histories** to qualify at the primary stage, t = 17.75. A failed run is saved as failed and not replaced.

## Forecasts

All on the primary stage and φ = 0.1.

| | Statement | p |
|---|---|---:|
| N1 | With a 50 nm gap, at most 5 contacts open by Π = 4, in every history | 0.65 |
| N2 | With a 5 nm gap, at least half the contacts open by Π = 4, in every history | 0.60 |
| N3 | The number open at Π = 4 never increases as the gap widens, in every history | 0.85 |
| N4 | With a 50 nm gap, the first contact to open lies at radius ≥ 0.5 in at least four histories | 0.70 |
| N5 | With a 50 nm gap, the first contact to open is in the lowest quarter of opening thresholds, in every history | 0.80 |
| N6 | With a 20 nm gap, the first five openings are farther apart in the contact graph than random sets of five, in at least four histories | 0.65 |
| N7 | With a 50 nm gap, setting φ = 1 gives at least ten times as many openings at Π = 4 as φ = 0.1, in every history | 0.50 |

Reasons:
- **N1, N5:** my rough estimate puts gap conductance at about 40 times membrane conductance for a 50 nm gap. The gap pressure is then nearly uniform, the lowest-threshold contact opens first, and its sink holds the rest down.
- **N2:** at 5 nm the coupling is about 0.04, so contacts act alone and open when Π s_i exceeds θ_i. Whether half do by Π = 4 depends on how low the supply falls inside the embryo, which I have not looked at.
- **N3:** stronger coupling can only spread a sink's influence.
- **N4:** most contacts lie outside half the radius, and the resource supply is higher there.
- **N6:** drainage should suppress openings next to an existing one.
- **N7:** I am unsure how much of the inhibition comes from the sink's low pressure.

Scoring is by the count held and the Brier score.

## What each outcome would mean

- **Few openings at realistic gaps (N1 holds):** hydraulic lateral inhibition through the gap could by itself select a small number of cavity sites. This would conflict with the hundreds of microlumens reported by Dumortier et al. 2019, unless the effective gap is much thinner than 50 nm or each contact holds many seeds.
- **Many openings at every gap:** selection must happen later, by coarsening, and nucleation carries no symmetry breaking.
- **A sharp transition in gap thickness:** the gap's effective conductance becomes the one parameter to pin down from data.

## Limits

- **One-way coupling.** Geometry, supply and identity come from the archived model, whose own pockets start opening at about t = 13.5 at the 50 Pa scale. The network calculation does not feed back on them.
- **Quasi-static.** Seeds hold negligible water, so the gap pressure follows the pump instantly. An opened pocket is a fixed-pressure sink; its growth is not integrated.
- **One seed per contact,** with the same radius everywhere. The only spread in thresholds is the 22% identity modulation.
- **The supply field** was built for the depletion hypothesis, which the 4 December studies refuted as a cause of opening. Here it only modulates pumping.
- **Cap angle.** The module's 35° angle is kept, where the calibration note used 74°. This changes P_open,0 by a constant factor and nothing in the dimensionless results.
- **History 1315's identity is not timestep-converged** at dt 0.25, and histories 1311–1313 have not been step-checked in this module.
- No rescue: the study runs once.

## Build record (6 December 2026)

- **Runner:** `benchmarks/blastocyst_calibrated_nucleation.py`. **Tests:** `tests/test_blastocyst_calibrated_nucleation.py`, 7 tests: the uncoupled limit (order and levels equal θ/s), the strongly coupled limit (lowest threshold first, then full inhibition), event levels against a direct solve with water balance, conductance units, scoring, and the physical table.
- **Module change:** `embryo/live_cavity.py` gains an optional read-only `observer` callback at the start of each hydraulic step. It is off by default.
- **Loop check:** the model was run past the first contact graph and one snapshot was solved end to end. It prints no outcome and I looked at none.
- **Not exercised before the run:** histories 1311–1313 to t = 18.
