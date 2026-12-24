# Seed-size spread and cavity site: does variation in seed radius decide the site?

Claude session, 6 December 2026. Drafted, built, registered and run in one go at the user's go-ahead ("Yes, run it"). Study `blastocyst-seed-spread-site-v1`. The registration time and file hashes are in `registration.json` in the output folder.

## Question

The [junction-threshold study](blastocyst_junction_threshold_site_assessment.md) found that at a 50 nm gap the cavity site is decided by margins of a fraction of a percent among many contacts tied at the lowest opening threshold. The opening pressure of a seed scales as one over its radius, and every contact was given the same 1 µm seed. If seed radii vary between contacts, does that variation decide the site, how much is needed, and where does the site then fall?

## Design

Everything is as in the pump-gate study's `polar` arm: the same networks, conductances, pump and 1-hour ramp.

- **Seed radius.** a_i = a₀·exp(σ ξ_i), with a₀ = 1 µm and ξ_i standard normal, independent between contacts.
- **Opening pressure** of contact i is θ_i P₀ a₀/a_i (the lens law). An opened pocket starts at its own seed volume, so its pressure is continuous at opening, and it closes if it returns to that volume. After opening the lens law depends on volume only.
- **Spread σ:** 0.01, 0.03, 0.1 and 0.3, plus σ = 0 as the reference.
- **Draws:** 8 per history and σ. One (history, draw) uses the same ξ for every σ, arm and gap.
- **Arms.** `open`: no junction barrier. `sealed`: the opening pressure of outer–outer contacts doubled.
- **Gap:** 50 nm (primary) and 20 nm. 740 runs, including 80 at the tighter tolerance.
- **Stop and selected site** as before: the largest pocket when the pockets hold 1 pL; singly selected if it holds at least 80%.

**σ has no measured value.** Seeds stand for pre-existing microlumina or adhesion defects, and I know of no measurement of their size distribution. The scan asks how much spread matters.

## Gates on the study

1. **Tolerance.** Draw 0 of every configuration is repeated at 10⁻⁸. Selected contact and contacts ever opened must agree in at least 76 of 80.
2. **Reproduction.** At σ = 0, `open` must equal the pump-gate study's `polar` arm and `sealed` the junction study at τ = 2, in all 20 runs.
3. **Validity.** At least 95% of the 640 scored runs must reach 1 pL with a selected site. An invalid run counts against every fraction.

## Forecasts

Fractions are over the 40 draws of a pool (5 histories × 8) unless stated, at the 50 nm gap unless stated.

| | Statement | p |
|---|---|---:|
| S1 | `open`, σ = 0.01: the site differs from the σ = 0 site in at least 75% of draws | 0.85 |
| S2 | Both arms, σ ≤ 0.1: one site is singly selected in at least 95% of 240 runs | 0.75 |
| S3 | Both arms, every σ: the selected contact is the first to open in at least 90% of 320 runs | 0.80 |
| S4 | `open`, σ = 0.03: the site is outer–inner in 20–60% of draws | 0.45 |
| S5 | `open`, σ ≥ 0.03: the site is inner–inner in at least 5% of 120 draws | 0.70 |
| S6 | `sealed`, σ = 0.03: the site lies at 0.67–0.77 of the radius in at least 30% of draws | 0.25 |
| S7 | `sealed`, σ = 0.03: the median site radius is below 0.67 | 0.75 |
| S8 | `open`, σ = 0.3: the selected contact's identity threshold is above the floor (θ > 0.80) in at least 30% of draws | 0.40 |
| S9 | 20 nm, both arms, σ = 0.1: one site is singly selected in at least 50% of 80 runs | 0.30 |

Reasons:
- **S1:** the winning margin at σ = 0 was 0.00–0.03% among many tied contacts, so a 1% spread should reshuffle them.
- **S2, S3:** a spread separates the opening times, so the first opener has longer to drain the gap before the next threshold is reached. At σ = 0.3 a large late seed could overtake, which is why S2 stops at 0.1.
- **S4, S5:** with pressure uniform to 0.3%, the winner should be whichever floor contact has the largest seed, regardless of type, including unpumped inner–inner contacts. I have not looked at how floor contacts divide between types; by raw counts outer–inner contacts are 38% and inner–inner 14%.
- **S6, S7:** outer–inner contacts sit at a mean radius of 0.59 and inner–inner at 0.35, both below the observed band, so a random floor contact should mostly be too deep.
- **S8:** the floor is 22% below the median threshold, about 0.8σ at σ = 0.3, so the floor still helps but no longer decides.
- **S9:** at 20 nm several pockets opened under every gate. A 10% spread delays the others but the ramp keeps rising.

## What each outcome would mean

- **A 1% spread reshuffles the site and selection survives:** the model selects one site robustly but its position is set by unmodelled microscopic variation. The model can then predict only a distribution of sites, which is the thing to compare with embryos.
- **That distribution is too deep, even with outer–outer contacts sealed:** uniform-pressure selection among floor contacts does not explain the cavity's depth. Something must favour contacts near 0.7 of the radius: a pump or supply gradient strong enough to beat seed variation, or seeds that are larger there.
- **Inner–inner sites occur:** the model allows a cavity to start between two inner cells fed only through the gap, which embryos do not show. That would point to a missing constraint.
- **Selection fails with spread:** the single-site result depended on equal seeds.

## Limits

- All limits of the nucleation race and pump-gate study apply: fixed geometry, a smooth open gap, no closure hysteresis, growth past 1 pL not followed.
- **Seed radii are independent of contact type, area and position.** Real defects may not be.
- **One seed per contact.**
- **Forty draws per pool** resolve fractions to about ±0.15 at 95%.
- **The identity floor** is the archived model's; identity in history 1315 is not timestep-converged.
- No rescue: the study runs once.

## Build record

- Four tests pass, including that equal seeds reproduce the junction-study integrator and that pressure is continuous at opening.
- The build check runs full loops for both arms at σ = 0.05 and 0.5 with draw 99, on history 1313 at a 35 nm gap and 450 s ramp, all outside the registered grid, and prints timing only.
