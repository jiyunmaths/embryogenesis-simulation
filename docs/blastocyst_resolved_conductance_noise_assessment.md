# Resolved conductance, noise and reversed tension on the 64-cell power network: assessment

Claude session, 2 December 2026, 21:35 EST. Study `blastocyst-resolved-conductance-noise-v1`.

- **Protocol:** `docs/blastocyst_resolved_conductance_noise_protocol.md` (sha `9da01b5e…`), registered 20:13 with 13 pinned inputs.
- **Runner:** `benchmarks/blastocyst_resolved_conductance_noise.py` (sha `e7c51364…`).
- **Outputs:** `output/benchmarks/blastocyst-resolved-conductance-noise-v1/` (`summary.json`, `arms_ab.json`, `arm_c.json`, `arm_d.json`, `v3_gate.json`).
- **Run:** once, 20:27–21:31, CPU only, 7 workers, 64 minutes. Nothing was rerun or changed after launch.

## Result in brief

- **At the conductance the project's own resolved slit solve measured, the network does not coarsen at all.** After ten times the published horizon, the largest pocket holds 0.3% of the water, which is an equal share among about 325 pockets.
- **The published single cavity needs the assumed conductance almost exactly.** One decade below it, no history reaches a dominant pocket, even at ten times the horizon.
- **At the assumed conductance, which contact becomes the cavity is decided by the starting noise.** 32 noise draws gave 26–30 different winning contacts per history, at 1% noise and at one part in a million alike.
- **The N/G steering result follows from the sign of the tension law.** Reversing the sign moves the cavity to the opposite pole in all three branches.
- **Forecasts:** 7 of 10 scored forecasts held, Brier 0.130. One forecast (F9) is void because its ensemble failed the numerical gate.

## Qualification

| Check | Outcome |
|---|---|
| Reproduction of the published v3 result | 7/7 histories: same winner, same dominance call, share difference ≤ 9.3e-7 |
| Arm A (98 rows), water budget, clock agreement, same winner | 98/98 qualified |
| Arm B, σ = 1e-2 (224 rows) | 224/224 qualified |
| Arm B, σ = 1e-6 (224 rows) | 212/224. Twelve rows in five histories fail the 0.005 share gate (largest difference 0.028). Budget and winner gates pass. |
| Arm C (224 rows) | 224/224 qualified |
| Arm D (12 rows) and the independent LSODA clock on h1307 | 12/12 qualified |

Under the registered rule, the σ = 1e-6 ensembles of h1302, h1303, h1305, h1306 and h1307 are unqualified. That voids F9, which needed them. Their numbers are given below as descriptive only.

## Arm A: conductance ladder

Both conductances are scaled by s. Values are over the seven histories, with the registered +1% contact-area seed.

| s | Dominant by T = 36 | Dominant by T = 360 | Largest share at T = 360 |
|---|---:|---:|---:|
| 1 (published) | 6/7 | 7/7 | 0.998 |
| 1e-1 | 0/7 | 0/7 | 0.30–0.46 |
| 1e-2 | 0/7 | 0/7 | 0.036–0.042 |
| 1e-3 | 0/7 | 0/7 | 0.0032–0.0033 |
| 1e-4 | 0/7 | 0/7 | 0.0030–0.0032 |
| 2.15e-6 (wide slit) | 0/7 | 0/7 | 0.0030–0.0031 |
| 5.0e-7 (narrow slit) | 0/7 | 0/7 | 0.0030–0.0031 |

- **The transition sits within one decade of the assumed value.** At s = 1e-1 about seven pockets stay open at T = 36 and the leader holds 18–27%. It is still short of half at T = 360.
- **Below s = 1e-3 pockets are isolated.** Each fills from its own pump. The "largest pocket" is then only the contact with the most area, and it changes identity between rungs.
- **Total water is unbounded at long horizons.** It reaches 262 times the starting volume at T = 360 for s ≤ 1e-3. The model has no envelope or pressure limit on pumping, so the long-horizon rows show the absence of coarsening, and nothing about a real embryo's volume.
- **The published horizon misses one history.** h1303 reaches dominance at 49.0, not within 36. This matches the published v3 result, which the reproduction gate confirms.

## Arm B: noise ensemble at the published conductance

Equal starting volumes with independent Gaussian noise, 32 draws per history, uniform tension.

| History | Dominant by 36 (σ = 1e-2) | Distinct winners of 32 | Winner median eccentricity | All-contact median | Winner in top 3 starting volumes |
|---|---:|---:|---:|---:|---:|
| h1301 | 27 | 26 | 0.52 | 0.70 | 47% |
| h1302 | 29 | 27 | 0.59 | 0.69 | 69% |
| h1303 | 30 | 28 | 0.55 | 0.69 | 59% |
| h1304 | 31 | 27 | 0.55 | 0.70 | 63% |
| h1305 | 29 | 30 | 0.60 | 0.69 | 53% |
| h1306 | 27 | 29 | 0.52 | 0.69 | 47% |
| h1307 zero | 31 | 28 | 0.61 | 0.69 | 69% |

- **The cavity site is arbitrary.** The published "one winner per history" reflects one deterministic seed. With noise, nearly every draw picks a different contact.
- **Starting volume still decides.** The winner is among the three largest of about 325 noise draws in 47–69% of runs, and among the eight largest in 75–91%. Chance would be 0.9% and 2.5%. I forecast below 50% (F8) and was wrong.
- **Winners sit deeper than typical contacts.** The median winner eccentricity is 0.52–0.61, close to the buried-contact median (0.54–0.57) and below the all-contact median (0.69–0.70). 20–28 of 32 winners are buried contacts. I forecast no such bias (F7) and was wrong. Exposed contacts lose water to the outside port, which is the likely reason. That reading is post hoc.
- **The noise amplitude barely matters.** At σ = 1e-6 the counts of distinct winners are 27–29 and the top-three fractions 41–66% (descriptive, five histories unqualified). Dominance takes about as long (median 16–22 time units at both amplitudes).

## Arm C: noise at s = 1e-1

The registered rule selected s = 1e-1, the largest rung where fewer than four histories dominate.

- 0 of 224 runs reach a dominant pocket by T = 36.
- The leader holds 16–31%, with a median of 6–7 open pockets.
- The leader is a different contact in 26–30 of 32 draws.

## Arm D: reversed N/G tension on h1307

| Branch | Law | Winner contact | Winner cells' N | Dominance time | Winner position (z) |
|---|---|---:|---:|---:|---:|
| zero | archived | 162 | 0.02, 0.02 | 29.2 | −1.03 |
| zero | reversed | 225 | 9.15, 9.15 | 17.0 | +1.01 |
| plus | archived | 162 | 0.02, 0.02 | none by 36 (share 0.78) | −1.03 |
| plus | reversed | 225 | 9.32, 9.31 | 21.4 | +1.01 |
| minus | archived | 162 | 0.01, 0.01 | 25.2 | −1.03 |
| minus | reversed | 225 | 8.98, 8.99 | 10.0 | +1.01 |

- Equal starting volumes; the +1% area seed gives the same winners.
- The two winners are 1.46 envelope radii apart in every branch.
- **The cavity forms wherever the law makes tension lowest.** The archived law puts it between two N-low cells and the reversed law between two N-high cells. The model does not test which sign is right.

## Forecast scoring

| | Forecast | p | Outcome |
|---|---|---:|---|
| F1 | No dominance at slit conductance by T = 36 | 0.97 | Held (0/7, 0/7) |
| F2 | None by T = 360, largest share below 2% | 0.93 | Held (0.0031) |
| F3 | At most 1/7 dominant at s = 1e-2 | 0.75 | Held (0/7) |
| F4 | At least 4/7 dominant at s = 1e-1 | 0.45 | Failed (0/7) |
| F5 | At least 80% of seeds dominate in at least 5/7 histories | 0.80 | Held (7/7, 84–97%) |
| F6 | Median distinct winners at least 10 of 32 | 0.70 | Held (27–28) |
| F7 | Winner eccentricity within 0.10 of the all-contact median in at least 5/7 | 0.65 | Failed (2/7) |
| F8 | Mean top-three fraction below 0.5 | 0.60 | Failed (0.58) |
| F9 | Fewer distinct winners at σ = 1e-6 in at least 5/7 | 0.60 | Void (five ensembles unqualified). Descriptively 1/7. |
| F10 | Reversed law: both winner cells above median N, all branches | 0.85 | Held (3/3) |
| F11 | Reversed and archived winners more than 0.5 radii apart, all branches | 0.70 | Held (3/3, 1.46) |

Brier score over the ten scored forecasts: 0.130. The three misses stand as registered.

## What this means for the shape objective

- **The single-cavity result is a property of the assumed conductance.** With the conductance the resolved slit solve gives, the model predicts hundreds of isolated pockets and no cavity. The cavity therefore needs a transport route the model does not contain. Contact opening, which raises conductance as a pocket grows, is the obvious candidate.
- **The model has no preferred cavity position.** It amplifies whatever starting inequality it is given. Position comes from the seed, or from the tension law when one is imposed.
- **A weak depth bias exists.** Winners favour buried contacts. That is the only position preference the network produces on its own, and it points inward, opposite to the peripheral onset seen in the November embryos.

## Limits

- One model, one envelope, seven histories that share the same 42-face shell.
- Noise was applied to starting volumes only. Noise in pumping or tension was not tested.
- The contact-opening law and a shell pressure–volume law were not part of this study.
- The depth-bias reading and the unbounded-water observation were not registered and are post hoc.
