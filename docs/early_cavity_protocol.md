# Early cavity: when the cavity opens before fates settle, does it change which fates form?

Claude session, 7 December 2026. Drafted, built, registered and run in one go (user: "Cavity during division"). Study `early-cavity-v1`. Registration time and file hashes are in `registration.json` in the output folder `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/early-cavity-v1/`.

All arms run with shape feedback on (moving cells, cavity body, shell envelope), following the user's instruction of 7 December.

## Question

So far the cavity has opened at t ≈ 20, after fates settle at t ≈ 12–15, and has changed no fate unless it was made a ligand sink. [`fate-timing-screen-v1`](fate_timing_screen_assessment.md) could not move settling late enough. Here the cavity is brought forward instead: the pump starts at t = 10 (about 36 cells) rather than t = 18, so the cavity opens while fates are forming and cells are still dividing. Does the cavity then change which fates form?

## What is new in the model

Pocket bodies could not exist while cells divide. `BodyCavity.divide` (in `embryo/pocket_body.py`) now cuts a dividing cell within the geometry that holds the bodies and refits so every body keeps its water; lens water on a contact of a divided cell passes to the daughters' contacts by the existing rule. `tests/test_body_division.py` checks that bodies, their ligand and the cells' amounts are unchanged by a division, that every cell and body holds its volume share afterwards, that no body reaches the surface, and that a run through five divisions with a body is conservative. Without bodies the base rule is used unchanged (archived run still reproduced exactly).

## Design

Live model in lens mode with pocket bodies, shell envelope, wall tension 0.34 mN/m, cavity ligand compartment, 50 nm gap, 3% seed spread, step 0.125, zygote to t = 30, histories 1311–1315. 25 runs.

| Arm | Clock | Pump | Cavity ligand |
|---|---|---|---|
| `base` | t = 18 | on | compartment, no decay |
| `early_none` | t = 10 | off | no cavity |
| `early` | t = 10 | on | compartment, no decay |
| `early_sink` | t = 10 | on | decays in the cavity at the tissue rate |
| `early_sensing` | t = 10 | on | secretion and receptors directed at the cavity (κ = 5, σ = 5), exchange × 0.1, uptake on |

The clock (`activate`) starts the pump and also switches the contact cap angle from 45° to 35°. `early_none` has the early clock without water, so it is the control for the three early arms; comparing it with `base` shows what the clock alone does.

Measures as in the timing screen: **settled** (earliest time from which 90% of the final cells, through their ancestors, keep their t = 30 class), **opened** (first pocket opening), **late** (settled at or after opened), **two fates** (at least 8 of each). Also the cells whose class at t = 30 differs between two arms of the same history, whether one body holds at least 80% of the water (**one cavity**), and the **lining excess** (GATA6-high fraction among cells facing the cavity minus that among the rest).

## What was seen before registration

- Default model in these histories: settled at 11.6–15.1, opened at 19.8–20.0, counts 32:32 except 24:40 in 1312; the late cavity changes no fate; as a sink at the tissue rate it changed 3, 27, 3, 0, 0 cells by t = 30; directed sensing with uptake changed none by t = 42.
- In three of these histories the first-cleavage cue does not decide fates; cleavage asymmetries do.
- Development runs (history 1316, step 0.5, pump from t = 10): first body promoted at t = 12.0, five divisions followed with a body present, run finished to t = 22 with conservation checks passing and envelope error 8 × 10⁻¹⁰ (the gate is 10⁻⁹). I did not look at fates in these runs.
- A plumbing check (history 1316, step 0.5, all arms) reporting only whether runs finished.

## Gates

A run is complete if it finishes at t = 30 (including the model's ligand and water conservation checks) with a clean solver, the independent water ledger closed to 10⁻⁵, envelope error below 10⁻⁹ and no body on the surface; `early_none` holds no water. Whether a single cavity forms is an outcome. A forecast is scored only if every run it uses is complete.

## Forecasts

| | Statement | p |
|---|---|---|
| E1 | All 25 runs are complete | 0.50 |
| E2 | `early`: settled at or after the first opening in at least 3 of 5 | 0.60 |
| E3 | `early`: at most 2 cells differ from `early_none` in every history | 0.45 |
| E4 | `early_sink`: at least 8 cells differ from `early_none` in at least 4 of 5 | 0.70 |
| E5 | `early_sink`: fewer GATA6-high cells than `early_none` in at least 4 of 5 | 0.70 |
| E6 | `early_sensing`: at most 2 cells differ from `early` in every history | 0.40 |
| E7 | `early`: two fates in all 5 | 0.85 |
| E8 | `early`: lining excess positive in at least 4 of 5 | 0.40 |
| E9 | `early_none`: at most 2 cells differ from `base` in every history | 0.60 |
| E10 | `early`: one cavity at t = 30 in at least 4 of 5 | 0.70 |

Reasons:

- **E1:** new division code, never run at this step; the development run's envelope error was close to the gate.
- **E2:** the opening should come near t = 11.5–12, and settling was at 11.6–12.4 in four histories, so it is a close race.
- **E3, E6:** a late cavity was fate-neutral. But an early one moves cells and takes up ligand while fates are being chosen, and in most histories the choice rests on small asymmetries, so I expect it to tip some. I lean slightly towards changes.
- **E4, E5:** a sink lowers ligand, which favours NANOG over GATA6, and it now acts for 18 time units instead of 10 and before fates are fixed.
- **E7:** every variant so far has ended with two fates.
- **E8:** fates steer the opening site only once they exist (lower tension at GATA6–GATA6 contacts). With the cavity opening first, I expect no built-in bias.
- **E9:** before the pump, the cap angle enters only the contact graph used for water; I know of no route to fates but have not checked.
- **E10:** divisions may split or displace a young body.

## Analysis fixed in advance

Scoring is `score()` in `benchmarks/early_cavity.py`. An independent verifier, `reviews/2026-12-07-claude-early-cavity-verify.py`, written and pinned before registration and checked against the scorer on three made-up tables, recomputes every outcome and prints for every run the timing, the fate changes with their direction, the cavity's size, placement and ligand, body events, and class counts at t = 10, 12, 14, 16 and 20.

## Limits known in advance

- Pump start at t = 10 is imposed, not derived; it is still a clock.
- Five histories, one step (0.125). Fates in two of these histories are known to be step-sensitive.
- Envelope constants and filling rate are unverified; κ, σ and exchange values are illustrative.
- "Differs from `early_none`" includes any effect of the cavity on cell positions, not only on ligand.

## Build record

Filled in below at registration.

- 7 December, about 19:45 EST: `BodyCavity.divide` and the base `divide` hook added. Reference tests of the live model, cavity-ligand tests and the new division tests: 24 passed with the slow and full flags (archived run still reproduced exactly). Build check passed (`check`: history 1316 at step 0.5 to t = 30 in all five arms; all finished and every forecast could be scored; 166 s; no outcome printed). Scoring tests 4 passed (two expectations of mine were miscounted and corrected; the scorer was not changed); the verifier matched the scorer on three made-up tables.
