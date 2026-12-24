# Inner contacts and cavity site: what keeps a cavity from starting between two inner cells?

Claude session, 6 December 2026. Drafted, built, registered and run in one go at the user's request ("work on item 3 while the live study runs"). Study `blastocyst-inner-contact-site-v1`. The registration time and file hashes are in `registration.json` in the output folder.

## Question

In the [seed-spread study](blastocyst_seed_spread_site_assessment.md) a cavity started between two inner cells in 8–22% of draws. Those contacts are unpumped and fill through the gap. Embryos do not show this. Two simple constraints could prevent it. How strong must each be, and what does each do to the rest of the site distribution?

## Design

Everything is as in the seed-spread study at the 50 nm gap: the same networks, polar pump gate, 1-hour ramp, arms (`open`, and `sealed` with the outer–outer opening pressure doubled) and the same seed deviates, so runs are paired draw by draw. Seed spreads: 3% and 10%.

| Constraint | Change |
|---|---|
| `none` | reference; must reproduce the seed-spread study |
| `no-seed` | inner–inner contacts carry no seed and cannot open |
| `gap-0.1`, `gap-0.01`, `gap-0.001` | gap conductance of every edge touching an inner–inner contact multiplied by 0.1, 0.01 or 0.001 |

- Conductance scales as the gap cubed, so the three factors correspond to an inner gap of about 23, 11 and 5 nm against 50 nm elsewhere.
- **Neither constraint has direct support.** `no-seed` stands for seeds needing a polarized cell; the reduced gap stands for tighter packing or stronger adhesion between inner cells. The scan asks what would be needed.
- 900 runs, including 100 at the tighter tolerance.

## Gates

1. **Tolerance.** Draw 0 of every configuration is repeated at 10⁻⁸; selected contact and contacts ever opened must agree in at least 95 of 100.
2. **Reproduction.** `none` must equal the seed-spread study in all 160 runs.
3. **Validity.** At least 95% of the 800 scored runs must reach 1 pL with a selected site.

`no-seed` removes inner–inner sites by construction. That is a check, not a forecast.

## Forecasts

Fractions are over pools of 40 draws per arm and spread.

| | Statement | p |
|---|---|---:|
| I1 | `gap-0.1`, 3% spread: no inner–inner site in either arm (80 runs) | 0.80 |
| I2 | `gap-0.1`, 10% spread: an inner–inner site in at least 2 of 80 runs | 0.25 |
| I3 | `gap-0.01`: no inner–inner site at either spread in either arm (160 runs) | 0.90 |
| I4 | One site is singly selected in at least 95% of all 800 runs | 0.85 |
| I5 | `no-seed`, `open`, 3% spread: the site is outer–inner in 30–55% of draws | 0.60 |
| I6 | `gap-0.01`, `sealed`, 3% spread: the median site radius is at least 0.58 | 0.60 |
| I7 | `gap-0.01`, `sealed`, 3% spread: the site lies at 0.67–0.77 of the radius in at least 30% of draws | 0.20 |
| I8 | `gap-0.01`, `open`, 3% spread: among draws whose reference site was not inner–inner, the site changes in at most 30% | 0.75 |

Reasons:
- **I1–I3:** an unpumped contact takes its pressure from its neighbours through the gap and loses some through its own membrane. At 50 nm the gap dominates by about 80 to 1, so its pressure is nearly the neighbours'. A tenfold cut leaves it roughly 10% lower, which a 3% seed spread should rarely overcome and a 10% spread occasionally could. A hundredfold cut should roughly halve it.
- **I4:** cutting inner edges removes some drainage paths, but outer contacts stay fully connected.
- **I5:** without inner–inner candidates, the lowest-threshold class is about 47% outer–inner by count; the reference gave 34% of non-inner sites.
- **I6, I7:** removing inner–inner sites (mean radius 0.35) should raise the `sealed` median slightly from 0.56. Few outer–inner contacts lie in the 0.67–0.77 band.
- **I8:** isolating inner contacts shifts pressures elsewhere by well under the 3% seed spread, so the same seed should usually still win.

## What each outcome would mean

- **A modest gap reduction (tenfold in conductance, a 23 nm inner gap) removes inner sites:** the missing constraint need not be strong, and a gap that narrows inwards would be enough.
- **Only strong isolation works:** the model needs inner contacts to be nearly cut off, or to lack seeds.
- **The rest of the distribution is unchanged (I8 holds):** the fix is neutral, and the outer–inner share stays where the seed-spread study put it.
- **Selection of one site fails under a constraint:** inner contacts were part of the drainage that enforced it.

## Limits

- All limits of the nucleation race, pump-gate and seed-spread studies apply.
- **50 nm outer gap only.** At 20 nm no variant selects one site, and that is not revisited.
- **"Inner" is geometric,** and the gap factor is applied to every edge touching an inner–inner contact, with no gradation.
- Forty draws per pool resolve fractions to about ±0.15; "none in 80" bounds the rate below about 4%.
- No rescue: the study runs once.

## Build record

- Two tests pass: only edges touching inner–inner contacts are scaled, and the scoring.
- The build check runs a full loop under each constraint on history 1313 at a 35 nm gap, 450 s ramp, 5% spread and draw 99, all outside the registered grid, and prints timing only.
