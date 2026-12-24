# Does an inner mass survive the embryo's fill rate when apolar cells are engulfed and ICM-class cells cannot repolarise? (engulfment-threshold-v1)

Drafted on 13 December 2026 after early-clock-division-v1, the fill-rate desk check
(`reviews/2026-12-13-claude-embryo-fill-rate-desk-check.md`) and the user's go-ahead. It was registered before any
run, and the registration time is in `registration.json`.

- Runner: `benchmarks/engulfment_threshold.py`.
- Tests: `tests/test_engulfment_threshold_study.py`.
- Verifier: `reviews/2026-12-13-claude-engulfment-threshold-verify.py`.

## Question

The embryo fills its cavity at the model's full pump rate and keeps about 22 inside cells at 64 cells and about 40
at 128 cells. At that rate the model keeps 4–8 and 0–4. The desk check proposed that the outer layer takes in the
inner cells instead of thinning. This study tests one reason it might: in the model an apolar cell on the outside
surface is not pulled back in, and it then regains polarity and stays out.

1. Does an apolar outside tension above the engulfment threshold keep an inner mass at the full pump?
2. Does stopping ICM-class cells from regaining polarity keep one?
3. Are both needed?

## What was known before drafting

All of this is post hoc reading of the model's code and of archived runs.

**The model's tensions** (read from the code on 13 December).

| interface | tension |
|---|---|
| cell–cell | 0.70 |
| cell–cavity | 0.85 |
| outside surface, polarised cell | 1.15 |
| outside surface, apolar cell | 1 + k = 1.725 in the chassis (k = 0.725) |

- The embryo's outside area is fixed by its volume, so what matters is who covers it. Covering a patch of an apolar
  cell with a polarised neighbour costs 1.15 + 0.70 per unit area (outside surface plus the new cell–cell
  contact). Leaving the apolar cell exposed costs 1 + k.
- So an apolar cell is engulfed only if 1 + k > 1.85, that is **k > 0.85**. The chassis has k = 0.725. It was set
  from a tension ratio of 1.5 between inner and outer cells (Maître et al. 2016, from memory), which is the
  engulfment threshold for the embryo's tensions but not for the model's. The model's threshold ratio is 1.61.
- With k = 0.725 a small exposed patch of an apolar cell lowers the energy by 0.125 per unit area. Once the cell
  polarises, it lowers it by 0.70.

**Polarity** (read from the code). A cell with an outside face gains polarity at up to 0.85 per time unit (half of
that when the face is 8% of its surface). A cell with no outside face loses it at 0.80 per unit. Nothing stops a
long-enclosed cell from repolarising. The TE/ICM class follows polarity with a lag of 3–4 units and does not act
on anything.

**The control** (early-clock-division-v1 `early128`: this chassis, full pump, 128 cells; read on 13 December).
Inner cells are cells with no face on the embryo's outside surface.

| | 32 cells | first 64-cell step (199 pL) | first 128-cell step (420 pL) | end (694 pL) |
|---|---|---|---|---|
| inner cells | 9, 11, 12, 8, 10 | 8, 6, 4, 7, 5 | 4, 4, 0, 0, 1 | 3, 2, 0, 0, 1 |
| ICM-class cells | 3, 4, 1, 3, 4 | 16, 16, 14, 14, 13 | 10, 11, 0, 2, 2 | 3, 4, 0, 0, 1 |

**A stronger tension without radial divisions** (polar-inheritance-v1 `strong`, k = 1.5, 64 cells, early clock):
3–5 inner cells at 32 cells, 2–8 at 64 cells and 0–2 at the end, against 2–4, 1–8 and 0 at k = 0.725. That
assessment read it as "only slightly" pulling cells in, with more rejected steps (up to 297). It started from few
inner cells, and no run has combined k above the threshold with the radial chassis.

**Tension rules that failed on this clock:** a doubled cavity-face tension for outer cells, lower cohesion, a lower
cavity-face tension for outer cells, apolar cavity-face contractility, and the seal without its nudge.

**The embryo** (desk check). Inside cells go from 11 at 32 cells to 22 at 62 cells (Niwayama et al. 2019). Its
cavity is 143–245 pL at 64 cells and 335–525 pL twelve hours later.

## Design

**Chassis.** early-clock-division-v1's `early128` arm, unchanged: radial 8→16 and 16→32 rounds, unequal polarity
inheritance, the passive TE/ICM layer, pump on at t = 9.125 (32 cells) at the full rate, 128 cells, histories
1311–1315, end at t = 34.5, step 0.125, GPU energy gradient. Its five archived runs are the control and are not
rerun.

| arm | k | lock |
|---|---|---|
| control (archived) | 0.725 | no |
| `k10` | 1.0 | no |
| `k15` | 1.5 | no |
| `lock` | 0.725 | yes |
| `lock_k10` | 1.0 | yes |
| `lock_k15` | 1.5 | yes |

That is 25 new runs.

- **k** enters as in polar-inheritance-v1: a cell's outside tension is (1 + 0.15 pol)(1 + k (1 − pol)). k = 1.0 is
  8% above the threshold ratio (1.74 against 1.61) and k = 1.5 is 35% above (2.17).
- **The lock.** A cell whose class is ICM at the start of a step cannot gain polarity in that step; it can still
  lose it. A daughter starts from the polarity the division gives it. Because class follows polarity, the lock
  closes a loop: a cell that has been apolar long enough to become ICM-class stays apolar wherever it is. This is a
  modelling assumption. In the embryo, inner cells lose the ability to form trophectoderm around the 32–64-cell
  stage (from memory, not re-read).
- With both changes off the class is the control's class (tested in a short run).
- k changes the outside tension from the start of the run, so the arms can differ from the control before the
  cavity opens.

## Records

early-clock-division-v1's records are kept. Added per step: the number of ICM-class cells, how many have an outside
face and how many of those are apolar, their share of the outside surface, the number of polarity rises the lock
held, and the largest polarity gain of an ICM-class cell before and after the lock.

## Measurements

- **Inner cells.** Cells with no face on the embryo's outside surface. A cell facing only the cavity is inner.
- **ICM-class cells.** Stage 1's class (v > 0.4 and v > u).
- **First 64-cell and 128-cell steps.** The first saved steps with that many cells.
- **One side.** The cosine between the ICM-class cells' mean position and the cavity's at the last water step; "on
  one side" means at most −0.5.
- **Label changes.** Cells whose end label differs from the control's cell of the same address.
- **End water against the control.** The ratio of cavity water at t = 34.5.

## Forecasts

"In ≥4/5" means in at least four of the five histories.

| item | claim | P |
|---|---|---|
| E1 | all 25 runs finish with a clean solver, a closed water ledger and complete records | .50 |
| E2 | `k15` has at least 12 inner cells at 32 cells in ≥4/5 | .25 |
| E3 | `k10` has at least 12 inner cells at its first 64-cell step in ≥4/5 | .15 |
| E4 | `k15` has at least 12 inner cells at its first 64-cell step in ≥4/5 | .25 |
| E5 | `k15` has at least 16 inner cells at its first 128-cell step in ≥4/5 | .12 |
| E6 | `lock` has at least 12 inner cells at its first 64-cell step in ≥4/5 | .12 |
| E7 | `lock_k10` has at least 12 inner cells at its first 64-cell step in ≥4/5 | .35 |
| E8 | `lock_k15` has at least 12 inner cells at its first 64-cell step in ≥4/5 | .50 |
| E9 | `lock_k15` has at least 16 inner cells at its first 128-cell step in ≥4/5 | .40 |
| E10 | `lock_k15` ends with at least 12 inner cells in ≥4/5 | .30 |
| E11 | `lock_k15` has more inner cells than `k15` at the first 128-cell step in ≥4/5 | .65 |
| E12 | `lock` has at least 5 ICM-class cells with an outside face at its first 128-cell step in ≥4/5 | .60 |
| E13 | `lock_k15` ends with at least 95% of the control's cavity water in all five histories | .80 |
| E14 | `k15`: at most 8 of 128 cells carry a different end label from the control, in ≥4/5 | .60 |
| E15 | `lock_k15` ends with at least 16 ICM-class cells on one side of the cavity in ≥4/5 | .30 |
| E16 | `lock_k15` ends with at least 2 NANOG-high and 2 GATA6-high cells among its ICM-class cells in ≥4/5 | .30 |

**Not blind.** Every forecast was set after reading the control and the archived `strong` arm. No run of this
chassis with k above 0.725 or with the lock existed when the forecasts were written.

**Undefined values.** An item is unscored if a run it needs did not finish. A missing reading counts against the
claim.

**The surface flag** (a cavity body touching the embryo surface) is reported per run and not scored. Two control
runs (1311, 1312) carry it.

## Reasoning

- **E1.** Stronger tension raised rejected steps before, and the lock can leave apolar cells on the surface, a
  state the model has not been run in. One control run already retried over 900 steps.
- **E2–E5.** The energy argument says k above 0.85 pulls an apolar cell in. The archived `strong` arm says the
  effect was slight, and a cell that polarises a little loses the pull: at k = 1.0 the pull is gone at polarity
  0.2, at k = 1.5 at 0.52. I expect repolarisation to win without the lock.
- **E6, E12.** With the lock alone the tension is still below the threshold, so exposed ICM-class cells should sit
  on the surface, apolar, instead of going back in.
- **E7–E11.** With the lock the pull persists. Whether the descent step can move a cell back under a thinning
  outer layer is untested, and the cavity grows by 17 pL per hour meanwhile.
- **E13.** The pump is capacity-limited and filled at full rate in runs whose junction seal was near zero.
- **E14.** Labels have been insensitive to tension rules in every earlier study, but k acts from the start here.
- **E15, E16.** These need E10 first. ICM-class cells were one-sided and of mixed fate wherever a mass survived.

## Interpretation fixed in advance

- **E4 and E5 hold.** The chassis sat below the engulfment threshold, and raising k is enough. k above 0.85 goes
  into the chassis.
- **E4 and E5 fail, E8 and E9 hold.** Repolarisation is the route by which inner cells are lost. Retention needs a
  commitment that blocks it, together with a tension above the threshold.
- **E6 holds.** The lock alone is enough and the threshold does not matter.
- **E12 holds and E6 fails.** Below the threshold a committed cell is exposed and stays exposed: the two changes
  are separately necessary.
- **E3–E9 all fail.** Retention is not a matter of the outside tension or of repolarisation. The next candidates
  are the geometry itself (whether the outer layer can thin in this cell representation) and attachment of the
  mass to the polar trophectoderm.
- **E9 holds and E10 fails.** The mechanism holds to the embryo's volume at 128 cells and gives way beyond it,
  where there is no embryo measurement.
- **E13 fails.** The lock changes the water balance, and the arm is not a clean test at the full pump.
- **E14 fails.** The tension change moves fates, and identity must be re-scored on any chassis that adopts it.

## Rules

- **Registration and runs.** The study is registered before any outcome. Each run happens once. Failures are kept
  and none is rescued.
- **The build check** runs history 1316 at step 0.5, every arm, through summary and scoring.
  - It asserts only the mechanism's bookkeeping: the cell number, k, that no ICM-class cell gained polarity in a
    lock arm, that the lock did nothing elsewhere, and that a held polarity was carried by the model's own loop.
  - It prints no outcome, and no inner-cell count was read from it.
- **The verifier** was written before outcomes and is pinned.
- **Pinned files:** this protocol, the runner, the verifier and the tests; early-clock-division-v1's and
  inner-retention-volume-v1's runners; stage 1's runner and the design; the chassis runners and every model file
  the runs import; the five archived `early128` runs.
