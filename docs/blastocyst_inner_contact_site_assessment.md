# Inner contacts and cavity site: a tenfold cut in inner gap conductance removes inner sites (v1)

Claude session, 6 December 2026. Assessment of `blastocyst-inner-contact-site-v1`, registered at 15:14:30 EST and run once at 15:14 (900 runs, under a minute). [Protocol](blastocyst_inner_contact_site_protocol.md) · [Runner](../benchmarks/blastocyst_inner_contact_site.py) · [independent verifier](../reviews/2026-12-06-claude-inner-contact-site-verify.py) · output in `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-inner-contact-site-v1/`.

## Result

**Seven of eight forecasts held (Brier 0.132). Either constraint removes cavity sites between inner cells, and a modest one is enough: a tenfold cut in the gap conductance around inner–inner contacts (an inner gap of about 23 nm against 50 nm) leaves none at a 3% seed spread. The rest of the site distribution does not change.**

- **Study gates.** The tolerances agree in 100 of 100 repeated runs. The reference reproduces the seed-spread study in 160 of 160 runs. All 900 runs reached 1 pL. The verifier reproduces every gate, statistic and outcome.

**Inner–inner sites** (of 80 runs per cell, both arms pooled):

| Constraint | 3% spread | 10% spread |
|---|---:|---:|
| none | 13 | 14 |
| no seed on inner–inner contacts | 0 | 0 |
| inner gap conductance × 0.1 | 0 | 2 |
| × 0.01 | 0 | 0 |
| × 0.001 | 0 | 0 |

**Site type with inner sites removed** (40 draws per row, 3% spread; the three gap factors and `no-seed` agree to within one draw):

| Arm | Outer–inner | Outer–outer | Median radius | In 0.67–0.77 |
|---|---:|---:|---:|---:|
| `open` | 15 (37.5%) | 25 | 0.81 | 3% |
| `sealed` (outer–outer barrier × 2) | 40 (100%) | 0 | 0.60 | 17.5% |

- **The fix is neutral.** Among the 35 `open` draws whose reference site was not inner–inner, the site changed in none under a hundredfold cut. Where the reference site was inner–inner, the site moved to another candidate.
- **One-site selection holds** in 99% of the 800 runs. The exceptions (7 runs) are at a 10% spread under a gap constraint, where a second contact opened.
- **Opening time is almost unchanged:** the mean time to 1 pL moves by under 3% for cuts down to a hundredfold.

## Reading

1. **Inner sites existed only because the 50 nm gap was assumed uniform all the way in.** An unpumped contact takes its pressure from its neighbours through the gap. Cutting that link tenfold lowers its pressure by enough that a 3% seed advantage no longer wins.
2. **The requirement is mild.** Conductance goes as the gap cubed, so a tenfold cut is an inner gap just under half the outer one. With a 10% seed spread a hundredfold cut (about 11 nm) is needed.
3. **Combined with a barrier on outer–outer contacts, every site is outer–inner.** In the `sealed` arm with any inner constraint the first cavity is between an outer and an inner cell in 40 of 40 draws, which is what embryos show.
4. **Without the outer–outer barrier the site is outer–outer in about 62% of draws.** Removing inner sites does not help there.
5. **Depth is unchanged in substance.** The `sealed` median rises from 0.56 to 0.60, and 17.5% of sites lie in the 0.67–0.77 band. As noted in the seed-spread assessment, that band is a weak target for contact midpoints.

## What the model now needs, stated plainly

For the first cavity to be between an outer and an inner cell, the nucleation model needs three assumptions that are not measured here:

- a gap wide enough for one site (about 50 nm between outer cells);
- outer–outer contacts harder to open than outer–inner ones, by more than the seed spread;
- inner–inner contacts poorly connected to the gap (a gap at most about half as wide), or without seeds.

Each is plausible, and each is an input. The model then predicts the contact type, but not which contact.

## How much the forecasts tested

- I1–I3 followed from a one-contact pressure balance and were expected. I2 was an estimate I rated unlikely; it held at exactly the threshold (2 of 80).
- I8 was the informative one: the constraint could have reshuffled the whole distribution and did not.
- I7 was forecast to fail and did.

## Limits

- All limits of the nucleation race, pump-gate and seed-spread studies apply: fixed geometry, a smooth open gap, no closure hysteresis, growth past 1 pL not followed.
- **50 nm outer gap only.**
- **"Inner" is geometric,** and the gap factor is applied to every edge touching an inner–inner contact with no gradation.
- **Neither constraint has direct support.**
- "None in 80" bounds the rate below about 4%.
