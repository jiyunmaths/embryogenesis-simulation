# What expels the inner cells? (inner-retention-volume-v1)

Drafted on 12 December 2026 after the user approved the priority list
(`reviews/2026-12-12-claude-next-tests-priority.txt`) and Codex's comments on it. It was registered before any run,
and the registration time is in `registration.json`.

- Runner: `benchmarks/inner_retention_volume.py`.
- Tests: `tests/test_inner_retention_volume_study.py`.
- Verifier: `reviews/2026-12-12-claude-inner-retention-volume-verify.py`.

## Question

Every route to an organised ICM stops at the same point: the growing cavity pushes the inner cells to the surface.
Before adding a mechanism to hold them, this study asks what drives the loss:

1. the cavity's volume (stretch of the outer layer);
2. time spent beside a cavity;
3. the fill rate;
4. the number of cells available to cover the cavity.

If it is volume and cell number, the remedy is calibration: the embryo's cell number per cavity volume. If cells
leave at a fixed volume, the layout itself is unstable and the mechanics must change.

## What was known before drafting

All of this is post hoc reading of archived runs. None of it was a registered measure.

**The radial chassis, late clock** (oriented-division-v1 radial_polar-supply, the `grow` arm here):

| time | cavity (pL) | inner cells |
|---|---|---|
| 18.625 | 8 | 19–22 |
| 20 | 46 | 19–21 |
| 24 | 157 | 14–18 |
| 28.125 | 271 | 9–13 |
| 34.5 | 448 | 2–5 |

**The same chassis on the early clock** loses the same share of its peak at the same volumes (78/79% kept at about
150 pL, 51/55% at about 260 pL, 10/17% at about 450 pL), about 10 units earlier. The absolute counts differ: 7–8
against 16–17 at 150 pL (Codex).

**A volume hold on the frozen reference** (lumen-sign-v1, early clock, 10 histories): 23 inner cells at 64 cells and
254 pL. Held at 254 pL for 16 units, 15 remain. With growth to 695 pL, none remain. At half rate (5 histories,
474 pL), 3 of 12 remain.

**Cell number.** division-128-v1 (frozen reference, 128 cells) ends with 33–36 inner cells at 168–174 pL, against a
peak of 33–37. It never reached the larger volumes.

**Codex's pilot** (inner-expulsion-pilot-v1, histories 1311 and 1313, steps 0.125 and 0.0625, to t = 30). I read it
before registering, at the user's request, and recounted it
(`reviews/2026-12-12-claude-inner-expulsion-pilot-review.md`).
- Held at 150 pL from t = 23.75, the lineages inside at hold start were still inside at t = 30 in 13/15, 17/18, 13/17
  and 16/16. With filling to 323 pL they were inside in 9/15, 7/18, 8/17 and 4/16.
- At about 260 pL, 128 cells had 26–32 inner cells against 8–12 at 64 cells. At 323 pL they had 24–31 against 4–9.
- The pilot did not vary the hold volume or the fill rate, did not go past 323 pL, and recorded no pressure or
  thickness.

This study was trimmed after reading it: the fine-step pair, which the pilot covers, is dropped.

**Geometry.** The cells hold 268 pL. With a 448 pL cavity, 64 cells make a shell about 8 µm thick, under half a cell
diameter.

## Design

**Chassis.** Radial divisions, unequal polarity inheritance, embryo sign k = 0.725, with stage 1's TE/ICM layer
running passively so that classes are recorded. Late clock: the pump comes on at t = 18. Histories 1311–1315, end at
t = 34.5, GPU energy gradient.

| arm | change | step |
|---|---|---|
| `grow` | none (the chassis, run again) | 0.125 |
| `hold50` | cavity water held from 50 pL | 0.125 |
| `hold150` | held from 150 pL | 0.125 |
| `hold270` | held from 270 pL | 0.125 |
| `half` | half the pump capacity throughout | 0.125 |
| `grow128` | one more division round (128 cells), same pump | 0.125 |

That is 30 runs.

**The hold.** It is the pump-capacity cut of lumen-sign-v1: with capacity zero the water solver lowers the pump
level until the cavity's total water is constant, so the pump just balances the leak. It takes effect at the first
water step that starts with the cavity at or above the hold volume. Switching the pump off instead would let the
cavity drain (Codex's comment). The plateau is checked from the saved water.

**Same starting state.** The model is deterministic, so every arm equals `grow` until its change takes effect. The
exception is `grow128`, whose extra round starts before the pump.

## Records

Stage 1's records are kept: per step, each cell's address, class and inner flag; labels at the marks; the history
(cells, inner cells, cavity water); the cavity trace.

Added, one row per water step, at the step start:
- cavity water, cavity pressure, and the envelope's share of it;
- embryo radius;
- the number of outer cells and their thickness (cell volume over free surface): median, lowest tenth and minimum.
- where the ICM-class cells are: how many there are, how many have any free surface, the mean share of their
  surface that is free, their share of the embryo's outer surface and of the cavity's lining, and the cosine between
  their mean position and the cavity's (−1 is opposite sides).

**Why the last record.** In stage 2's control runs (read after that study finished, post hoc) the late-clock
chassis ends with 2–5 inner cells but 11–16 ICM-class cells. All of them still line the cavity on one side (cosine
−0.97 to −1.0), and the exposed ones are barely polarised. "Inner" means no free surface at all, so the count may
measure a lost cover more than a scattered mass. These records separate the two. They are reported, not scored.

## Measurements

- **Inner cells.** Cells with no free surface.
- **At equal volume.** A reading "at V pL" is taken at the first saved step whose cavity water is at least V.
- **Lineage share kept.** Take the cells that are inner at a starting step. For each, the share of its descendants
  (itself included) that are inner at the later step; then the mean over those cells. Daughters are matched by
  address. The default starting step is the first with at least 10 pL of water.
- **Hold onset.** The saved state at which the hold took effect.
- **Replay.** `grow` equals the archived run in addresses, labels and inner flags at the five marks, and in end
  water within 0.01 pL.

## Forecasts

"In ≥4/5" means in at least four of the five histories.

| item | claim | P |
|---|---|---|
| N1 | all 30 runs finish with a clean solver, a closed water ledger and complete records | .70 |
| N2 | `grow` replays oriented-division-v1 radial_polar-supply (all 5) | .85 |
| N3 | `hold150` ends with at least 6 more inner cells than `grow` in ≥4/5 | .92 |
| N4 | `hold150`: at least 75% of the lineage share of the cells inner at hold onset is still inner at the end, in ≥4/5 | .45 |
| N5 | `hold50` ends with at least 15 inner cells in ≥4/5 | .65 |
| N6 | `hold270` ends with at least 4 more inner cells than `grow` in ≥4/5 | .80 |
| N7 | `half`: its inner count at 150 pL is closer to `grow`'s at 150 pL than to `grow`'s at the same time, in ≥4/5 | .70 |
| N8 | `grow128` keeps a larger lineage share at 270 pL than `grow` in ≥4/5 | .80 |
| N9 | `grow128` ends with at least 12 inner cells in ≥4/5 | .60 |
| N10 | `hold150` has end labels identical to `grow` in ≥4/5 | .75 |
| N11 | `grow128` ends with more than twice as many inner cells as `grow` in ≥4/5 (more inner volume, since its cells are half the size) | .85 |

**Not blind.** N3, N4, N8, N9 and N11 were set or revised after reading Codex's pilot, which tested the 150 pL hold
and the 128-cell arm in histories 1311 and 1313 up to t = 30. Before the pilot they were N3 .85, N4 .50, N8 .60 and
N9 .50; N11 is new. What the pilot could not show is the end state at t = 34.5 and 448 pL, the three other
histories, and N5, N6 and N7.

**Undefined values.** An item is unscored if a run it needs did not finish. A missing reading counts against the
claim. A tie in N7 counts against it.

**The surface flag** (a cavity body touching the embryo surface) is reported per run and not scored.

## Reasoning

These forecasts are not blind: the archived numbers above were read first.

- **N3, N6.** In lumen-sign-v1 and in Codex's pilot a hold kept most inner cells while growth lost them. `grow` ends
  with 2–5. `hold150` starts its plateau with about 16 and `hold270` with about 11.
- **N4.** The pilot's coarse-step holds kept 87% and 76% over 6.25 units. Here the plateau lasts about 11 units, and
  lumen-sign-v1 lost about a third over 16 units, so 75% is close to even.
- **N5.** `hold50` starts with 19–21 and holds for about 14 units at a volume where little had been lost.
- **N7.** `half` reaches 150 pL about 5 units later than `grow`. If volume decides, it should hold about 16 inner
  cells there; `grow` has about 10 at that later time. The slow drift at fixed volume pulls the two closer.
- **N8, N9, N11.** In the pilot the 128-cell arm had a larger lineage share at about 260 pL in all four comparisons,
  and 24–31 inner cells at 323 pL. The 64-cell count halves between 323 and 448 pL; if the 128-cell count does too,
  it ends near 12–15.
- **N10.** After 64 cells no label moved when growth stopped in lumen-sign-v1.

## Interpretation fixed in advance

- **N3, N6 and N7 hold.** The loss is set by cavity volume, not by time or rate.
  - If N4 also holds, a held volume is a stable layout, and the remedy is cell number per cavity volume.
  - If N4 fails, there is also a slow loss at fixed volume, and some retention mechanism is still needed.
- **N8 and N9 hold.** More cells relieve the loss. The next step is to match the embryo's cavity volume at each cell
  number and keep dividing.
- **N8 and N9 fail while N3 holds.** Volume matters but halving the cells does not help. The cause is then the
  cavity's size against the embryo, not the stretch per cell.
- **N3 fails.** Volume is not the driver. The stretch reading is wrong and the mechanics must be examined directly.
- **N11 holds while N9 fails.** More cells keep more inner volume, but not a full inner mass at 448 pL: the cavity is
  then also too large for 128 cells.
- **Step size.** The pilot found the hold effect larger at half the step, so these runs are a lower bound on it.

## Rules

- **Registration and runs.** The study is registered before any outcome. Each run happens once. Failures are kept
  and none is rescued.
- **The build check** runs history 1316 at step 0.5, every arm, through summary and scoring.
  - It asserts only the mechanism's bookkeeping: the water plateau, the hold trigger and the cell number.
  - It prints no outcome, and no inner-cell count was read from it.
- **The verifier** was written before outcomes and is pinned.
- **Pinned files:** this protocol, the runner, the verifier and the tests; stage 1's runner and the design; the
  chassis runners and every model file the runs import; the five archived radial_polar-supply runs.
