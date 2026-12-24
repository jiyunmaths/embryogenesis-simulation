# Junction threshold and cavity site: do harder-to-open outer–outer contacts move the site inward?

Claude session, 6 December 2026. Drafted, built, registered and run in one go at the user's go-ahead ("Yes, run it"). Study `blastocyst-junction-threshold-site-v1`. The registration time and file hashes are in `registration.json` in the output folder.

## Question

In the [pump-gate study](blastocyst_pump_gate_site_assessment.md), the established pump localization (`polar`: the basolateral membrane of outer cells) put the cavity site between two outer cells, at 0.77–0.87 of the radius. The embryo's cavity sits between outer and inner cells, at 0.67–0.77. Outer cells are joined by tight junctions, which the model ignores. If outer–outer contacts are harder to open, how much harder must they be before the site moves to an outer–inner contact, and where does it land?

## Design

Everything is as in the pump-gate study's `polar` arm at a 1-hour ramp: the same networks, conductances, 1 µm seed and pump. The one change is a factor τ on the opening threshold of every outer–outer contact.

- **τ scan:** 1, 1.25, 1.5, 1.75, 2, 2.5, 3, 4. The pump's limit is 3.47 opening pressures, so at τ = 4 no outer–outer contact can open by pumping alone.
- **The barrier acts on opening only.** Once open, a pocket follows the same lens law as before. A pocket that closes must pass the barrier again.
- **Gap:** 50 nm (primary) and 20 nm. **Tolerance:** 10⁻⁶ and 10⁻⁸. 160 runs.
- **Stop and selected site** as before: the largest pocket when the pockets hold 1 pL; singly selected if it holds at least 80%.
- **The crossover τ\*** of a history is the smallest scanned τ at which the selected contact is outer–inner.

**τ has no measured value.** I know of no measurement of the pressure needed to open a tight-junction-sealed contact relative to an unsealed one. The scan asks what would be needed.

## Gates on the study

1. **Tolerance.** The two tolerances must agree on the selected contact, contacts ever opened and number open at 1 pL in at least 76 of 80 configurations.
2. **Reproduction.** At τ = 1 the selected contact and the contacts ever opened must equal the pump-gate study's `polar` results in all 20 runs.
3. **A history counts** only if all eight τ values give a selected site at 50 nm. Scoring needs at least four histories.

## Forecasts

At the 50 nm gap unless stated.

| | Statement | p |
|---|---|---:|
| J1 | τ\* exists and is at most 2, in every history | 0.80 |
| J2 | τ\* is at most 1.5, in at least four histories | 0.45 |
| J3 | One site is singly selected at every τ, in every history | 0.55 |
| J4 | At τ = 2.5 the site is outer–inner at 0.67–0.77 of the radius, in at least four histories | 0.50 |
| J5 | At τ = 2.5 the site is the contact the `basal` gate selected, in at least three histories | 0.35 |
| J6 | From τ\* upward the site is outer–inner at every scanned τ, in every history | 0.85 |
| J7 | τ = 4 selects the same contact as τ = 3, in every history | 0.75 |
| J8 | At 20 nm no site is singly selected, at any τ in any history | 0.70 |

Reasons:
- **J1:** outer–inner contacts are pumped at half strength, so with no gap exchange they would open at twice the pump level, giving τ\* = 2. Gap exchange with fully pumped neighbours raises their pressure, so τ\* should be at or below 2. This is close to forced by the gate weights.
- **J2:** how far below 2 depends on how strongly the gap averages pressure between neighbours. I do not know; the pump-gate result (type decided the site) says the averaging is incomplete.
- **J3:** near τ\* an outer–outer and an outer–inner contact reach threshold at nearly the same time and could both survive to 1 pL.
- **J4, J5:** under `polar` an outer–inner contact is helped by fully pumped outer–outer neighbours, so the winner may sit further out than under `basal` and be a different contact.
- **J6:** above τ\* the first opener is outer–inner, and it then drains the gap. A later outer–outer opening could still overtake.
- **J7:** above the crossover the outer–outer barrier should stop mattering, unless outer–outer contacts still open at τ = 3 after the first pocket and change the winner.
- **J8:** the 20 nm gap failed to select one site under every gate in the pump-gate study.

## What each outcome would mean

- **A modest barrier (τ\* ≤ 1.5) gives an outer–inner site at the observed depth:** the established pump polarity plus a tight-junction barrier is enough to place the cavity, with no basal enrichment needed. The barrier's size would then be the quantity to measure.
- **τ\* near 2 or above:** the junction barrier must roughly double the opening pressure, which is a strong requirement with no support yet.
- **Selection fails near τ\*:** the site is ambiguous when the two contact types compete evenly.
- **The site lies outside 0.67–0.77:** a barrier moves the type but not to the right depth.

## Limits

- All limits of the nucleation race and pump-gate study apply: fixed geometry, one seed radius, a smooth open gap, no closure hysteresis, growth past 1 pL not followed.
- **One barrier factor for all outer–outer contacts,** with no dependence on junction maturity or on position.
- **Tight junctions would also change the gap conductance** between outer cells and to the outside. That is not changed here.
- **Outer and inner are read from geometry.** Identity in history 1315 is not timestep-converged.
- No rescue: the study runs once.

## Build record

- Four tests pass, including that a barrier equal to the threshold reproduces the pump-gate integrator.
- The build check runs full loops at τ = 1.1, 1.6, 2.2 and 5 on history 1313 at a 35 nm gap and 450 s ramp, all outside the registered grid, and prints timing only.
