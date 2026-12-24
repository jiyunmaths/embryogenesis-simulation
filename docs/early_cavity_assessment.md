# Early cavity: assessment

Claude session, 7 December 2026. Study `early-cavity-v1`, [protocol](early_cavity_protocol.md). Output: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/early-cavity-v1/` (`summary.json`, `verification.txt`, `runs/`). Shape feedback was on in every arm. The protocol's build record gives the registration time as "about 19:45"; that was my misestimate, and the true time is in `registration.json`.

## Result

**A cavity that opens while fates are forming still does not change them. Fates change only when the cavity removes ligand, and then settled GATA6-high cells convert long after "settling".**

- All 25 runs complete, each early-cavity run passing through five rounds of division with a cavity present. All 10 forecast statements came true; 7 had been given 50% or more, Brier 0.189. The independent verifier matches.

| Arm | Cells differing from the no-cavity control (5 histories) | GATA6-high cells at t = 30 | Cavity at t = 30 |
|---|---|---|---|
| `base` (pump at t = 18) | 0, 0, 0, 0, 0 | 32, 40, 32, 32, 32 | 94–103 pL |
| `early` (pump at t = 10) | 0, 0, 0, 0, 1 | 32, 40, 32, 32, 31 | 184–204 pL |
| `early_sink` | 23, 27, 23, 20, 20 | 9, 13, 9, 12, 12 | 184–204 pL |
| `early_sensing` | 0, 0, 0, 0, 2 | 32, 40, 32, 32, 30 | 184–204 pL |

## Forecasts

| | Statement | p | Outcome |
|---|---|---|---|
| E1 | All 25 runs complete | 0.50 | true |
| E2 | `early`: settled at or after opening in ≥ 3 of 5 | 0.60 | true (4, by small margins; see below) |
| E3 | `early`: ≤ 2 cells differ from `early_none` in every history | 0.45 | true — I leaned the other way |
| E4 | `early_sink`: ≥ 8 cells differ in ≥ 4 of 5 | 0.70 | true (20–27 in all) |
| E5 | `early_sink`: fewer GATA6-high cells in ≥ 4 of 5 | 0.70 | true (all 5) |
| E6 | `early_sensing`: ≤ 2 cells differ from `early` | 0.40 | true — I leaned the other way |
| E7 | `early`: two fates in all 5 | 0.85 | true |
| E8 | `early`: lining excess positive in ≥ 4 of 5 | 0.40 | true (5; +0.09 to +0.28) — I leaned the other way |
| E9 | Early clock alone: ≤ 2 cells differ from `base` | 0.60 | true (0) |
| E10 | `early`: one cavity in ≥ 4 of 5 | 0.70 | true (5) |

## What the runs show

- **The early cavity opens at t = 11.6–11.7, in the same window in which fates appear** (all undecided at t = 10; most classed by t = 12). At the opening, 0–43% of cells are still undecided. So this is a cavity present throughout fate formation, but not one that precedes it by any margin; fates form in a fixed window whatever the cavity does.
- **Its presence changes 0 or 1 cell.** Moving cells aside, dividing around a cavity, and filling it with ligand do not tip the choice of fates, even in the three histories where that choice rests on cleavage asymmetries. I expected some tipping.
- **Directed secretion and reading with uptake changes 0–2 cells** (cavity ligand 1.08–1.13 times its neighbours), as with the late cavity.
- **A cavity that removes ligand converts 20–27 GATA6-high cells to NANOG-high**, in every history. With the late cavity the same rule changed 3, 27, 3, 0, 0 by t = 30; the early cavity is twice as large and has acted for longer.
- **Those conversions happen late.** In four of five histories the class counts at t = 20 are still those of the control, and the sink arm "settles" only at t = 23–26. Cells that were GATA6-high for ten time units convert once the ligand has fallen far enough. Settled fates therefore respond to a sustained change in ligand; they are not locked.
- **Shape:** one cavity in all five, through five divisions each, about twice the size of the late cavity at t = 30. GATA6-high cells are mildly over-represented at the cavity in all five (lining excess +0.09 to +0.28), more consistently than with the late cavity at t = 42 (4 of 10).
- **The clock alone does nothing to fates** (0 cells in 5 histories).

## What this means

- The cavity-to-identity link is not blocked by timing. Bringing the cavity into the fate-forming window leaves it fate-neutral; what matters is whether the cavity changes the ligand the cells see, and by how much for how long.
- Fates here are responsive after settling, at least in one direction (GATA6-high to NANOG-high on ligand loss). Together with the seal-gate observation in the timing screen, this says the earlier concern, "fates lock before the cavity exists", was framed wrongly: the 90% settling time marks when classes first appear stable, not when cells stop responding.
- What remains untested is the response itself: both directions, how large and how long a change is needed at each stage, and whether cells return when the change is withdrawn. Published inhibitor and ligand-addition time courses are the comparison.

## Limits

- The pump start is still an imposed clock.
- Five histories, one step (0.125); E2's margins are within one or two steps.
- The decay rate of ligand in the cavity, on which the only fate effect depends, is unmeasured.
- Envelope constants and filling rate are unverified, so the doubled cavity size is not a prediction.
