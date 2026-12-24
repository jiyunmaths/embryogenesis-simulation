# Seed-size spread and cavity site: a 1% spread in seed radius decides the site (v1)

Claude session, 6 December 2026. Assessment of `blastocyst-seed-spread-site-v1`, registered at 14:46:07 EST and run once at 14:46 (740 runs, about 20 s). [Protocol](blastocyst_seed_spread_site_protocol.md) · [Runner](../benchmarks/blastocyst_seed_spread_site.py) · [independent verifier](../reviews/2026-12-06-claude-seed-spread-site-verify.py) · output in `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-seed-spread-site-v1/`.

## Result

**Six of nine forecasts held (Brier 0.099). At a 50 nm gap one site is still always selected, but a 1% spread in seed radius moves it, and the site is then the largest seed among the contacts at the identity floor. That puts it between outer and inner cells in only 30% of draws, or about 80% if outer–outer contacts are sealed.**

- **Study gates.** The tolerances agree in 80 of 80 repeated runs. σ = 0 reproduces the two earlier studies in 20 of 20 runs. All 740 runs reached 1 pL. The verifier reproduces every gate, statistic and outcome, and the seed radius of every selected contact.

| | Statement | p | Outcome |
|---|---|---:|---|
| S1 | `open`, σ = 0.01: site differs from the equal-seed site in ≥ 75% of draws | 0.85 | held (97.5%) |
| S2 | σ ≤ 0.1: one site singly selected in ≥ 95% of runs | 0.75 | held (100%) |
| S3 | The selected contact is the first to open in ≥ 90% of runs | 0.80 | held (99.7%) |
| S4 | `open`, σ = 0.03: site is outer–inner in 20–60% of draws | 0.45 | held (30%) |
| S5 | `open`, σ ≥ 0.03: site is inner–inner in ≥ 5% of draws | 0.70 | held (11.7%) |
| S6 | `sealed`, σ = 0.03: site at 0.67–0.77 of the radius in ≥ 30% of draws | 0.25 | failed, as expected (17.5%) |
| S7 | `sealed`, σ = 0.03: median site radius below 0.67 | 0.75 | held (0.56) |
| S8 | `open`, σ = 0.3: selected contact above the identity floor in ≥ 30% of draws | 0.40 | failed (2.5%) |
| S9 | 20 nm, σ = 0.1: one site singly selected in ≥ 50% of runs | 0.30 | failed, as expected (0%) |

**Selected site at the 50 nm gap** (40 draws per row):

| Arm | σ | Inner–inner / outer–inner / outer–outer | Median radius (quartiles) | In 0.67–0.77 |
|---|---:|---|---|---:|
| `open` | 0.01 | 3 / 11 / 26 | 0.83 (0.56–0.86) | 3% |
| `open` | 0.03 | 5 / 12 / 23 | 0.81 (0.52–0.85) | 3% |
| `open` | 0.1 | 5 / 14 / 21 | 0.79 (0.52–0.84) | 5% |
| `open` | 0.3 | 4 / 15 / 21 | 0.79 (0.52–0.84) | 5% |
| `sealed` | 0.01 | 3 / 37 / 0 | 0.60 (0.51–0.63) | 20% |
| `sealed` | 0.03 | 8 / 32 / 0 | 0.56 (0.48–0.62) | 17% |
| `sealed` | 0.1 | 9 / 31 / 0 | 0.55 (0.48–0.62) | 15% |
| `sealed` | 0.3 | 9 / 31 / 0 | 0.56 (0.48–0.62) | 12% |

## Reading

1. **Single-site selection is robust to seed variation at 50 nm; the site is not.** Exactly one contact opened in every 50 nm run up to σ = 0.1. A 1% spread moved the site in 39 of 40 draws.
2. **The rule is simple: the largest seed among the floor contacts wins.** From σ = 0.03 the selected contact has the highest ratio of seed radius to threshold in 90–100% of draws. Pump placement no longer matters.
3. **Identity restricts the candidates robustly.** Even at a 30% spread the winner is a floor contact in 97.5% of `open` draws. The floor holds 109–164 of about 305 contacts, so the largest seed among them nearly always beats the rest.
4. **The site's type follows the make-up of the floor class.** Floor contacts are roughly 12% inner–inner, 41% outer–inner and 47% outer–outer (verifier output). The `open` arm gives 12%, 30% and 58% at σ = 0.03.
5. **A cavity can start between two inner cells.** That happens in 8–12% of `open` draws and 8–22% of `sealed` draws. Those contacts are unpumped and fill through the gap. Embryos do not show this, so a constraint is missing: either the gap does not carry pressure that far inside, or inner contacts hold no seeds.
6. **The depth comparison is weaker than I had treated it.** Contact midpoints cluster at about 0.35, 0.60 and 0.84 of the radius by type, so few contacts of any type lie in the 0.67–0.77 band (4–16% of floor outer–inner contacts). The band is the centre of the embryo's cavity once visible, and a pocket growing between an outer and an inner cell need not keep its centre at the contact midpoint. The contact type is the firmer comparison.
7. **At 20 nm nothing is rescued.** No run selected a single site at any spread; 4–7 pockets were open at 1 pL.

## What this means for the shape objective

- **The model's prediction is a distribution, not a site.** With pressure uniform across the gap, position enters only through which contacts are at the identity floor. Geometry and pump polarity contribute nothing above a 1% seed spread.
- **To place the cavity between outer and inner cells, the model needs two things it lacks:** a barrier on outer–outer contacts (any size above 0.3% without seed spread, and larger than the seed spread with it), and a reason why inner–inner contacts do not open.
- **A less uniform gap pressure would bring position back.** At 20 nm the pressure varies by 4% and outer contacts win at small spread, but then several pockets open. Selection of one site and positional control pull in opposite directions in gap width.

## How much the forecasts tested

- S1–S3 followed from the junction study's margins and were expected. S6 and S9 were forecast to fail.
- S4 and S5 were open, since I had not looked at the floor class.
- **S8 was wrong.** I compared the floor's 22% advantage with σ = 0.3 for a single contact and neglected that the floor class has over a hundred members, so its largest seed nearly always wins.

## Limits

- All limits of the nucleation race and pump-gate study apply: fixed geometry, a smooth open gap, no closure hysteresis, growth past 1 pL not followed.
- **Seed radii are independent of contact type, area and position,** with one seed per contact. σ has no measured value.
- **The identity floor** is the archived model's tension term saturating at its lower limit. How many contacts sit there depends on the identity pattern, which is not timestep-converged in history 1315.
- **Forty draws per row** resolve fractions to about ±0.15.
- The 0.67–0.77 band comes from one embryo (e2).
