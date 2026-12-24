# What expels the inner cells: assessment (inner-retention-volume-v1)

Registered 12 December 2026 22:51 EST; run 22:52–00:27 on 4 GPU workers. All 30 runs finished clean, with no cavity
touching the surface. The independent verifier (`reviews/2026-12-12-claude-inner-retention-volume-verify.py`) matches
the runner's summary.

- Protocol: `docs/inner_retention_volume_protocol.md`.
- Runner: `benchmarks/inner_retention_volume.py`.

## Result

The inner cells are lost because the cavity outgrows the cells available to cover it. The loss follows cavity
volume, stops when the volume stops, does not depend on the fill rate, and is much smaller with twice as many
cells.

All 11 forecasts came true; 10 were on the forecast side. Brier score 0.087. Five of the forecasts were set or
revised after reading Codex's pilot, as the protocol states.

## Inner cells against cavity volume

Inner cells (no free surface) in the five histories, at the first step reaching each volume:

| cavity | 64 cells | 128 cells |
|---|---|---|
| 10 pL | 19–22 | 24–28 |
| 50 pL | 19–21 | 28–34 |
| 150 pL | 15–18 | 31–36 |
| 270 pL | 9–13 | 27–34 |
| 400 pL | 4–7 | 20–26 |
| 448 pL (end) | 2–5 | 16–24 |

Cavity pressure follows volume and is the same at both cell numbers: about 270 Pa at 50 pL, 620 Pa at 150 pL,
965 Pa at 270 pL and 1,356 Pa at the end.

## What each arm showed

**Holding the volume stops the loss.**

| hold | inner cells at hold start | at the end | plateau length |
|---|---|---|---|
| 53 pL | 19, 21, 20, 20, 19 | 19, 21, 20, 18, 18 | 14.25 units |
| 150 pL | 15, 18, 17, 15, 18 | 13, 18, 14, 15, 15 | 10.75 units |
| 271 pL | 9, 12, 11, 12, 13 | 9, 12, 11, 12, 13 | 6.4 units |

Normal growth ends with 4, 2, 4, 2, 5. During a hold the pressure rises by 1–5% and the outer cells' median thickness
changes by at most 0.5 µm.

**The fill rate does not matter.** At half rate the embryo reaches 150 pL 5.5 units later and has 17, 17, 15, 17, 17
inner cells there. Normal growth had 15, 18, 17, 15, 18 at 150 pL, and only 9, 10, 9, 12, 13 at that later time.

**More cells keep more.** With one more division round the embryo ends at the same 448 pL with 24, 19, 16, 23, 23
inner cells against 4, 2, 4, 2, 5. Its cells are half the size, so this is 8–12 against 2–5 in 64-cell
equivalents. The lineage share kept at the end is 33–68% against 10–26%.

**Fates.** End labels are identical between the 150 pL hold and normal growth in 5 of 5 histories.

## Forecasts

| item | claim | P | outcome |
|---|---|---|---|
| N1 | all 30 runs finish clean with complete records | .70 | true |
| N2 | `grow` replays the archived chassis (all 5) | .85 | true |
| N3 | `hold150` ends with ≥6 more inner cells than `grow` in ≥4/5 | .92 | true (9, 16, 10, 13, 10 more) |
| N4 | `hold150` keeps ≥75% of the lineage share from hold onset in ≥4/5 | .45 | **true** (80, 100, 76, 100, 83%) |
| N5 | `hold50` ends with ≥15 inner cells in ≥4/5 | .65 | true (5/5) |
| N6 | `hold270` ends with ≥4 more inner cells than `grow` in ≥4/5 | .80 | true (5, 10, 7, 10, 8 more) |
| N7 | `half` at 150 pL is closer to `grow` at 150 pL than at the same time, in ≥4/5 | .70 | true (5/5) |
| N8 | `grow128` keeps a larger lineage share at 270 pL than `grow` in ≥4/5 | .80 | true (5/5) |
| N9 | `grow128` ends with ≥12 inner cells in ≥4/5 | .60 | true (5/5) |
| N10 | `hold150` has end labels identical to `grow` in ≥4/5 | .75 | true (5/5) |
| N11 | `grow128` ends with more than twice as many inner cells as `grow` in ≥4/5 | .85 | true (5/5) |

The only forecast on the wrong side was N4: I gave the 150 pL plateau slightly worse than even odds of keeping 75%,
and it kept 76–100%.

## Where the ICM-class cells are

These records were reported, not scored. They test the post hoc reading from stage 2.

| arm, at the end | ICM-class cells | of them exposed | mean free share of their surface | share of the cavity lining | side cosine |
|---|---|---|---|---|---|
| normal growth, 448 pL | 11–16 | 7–14 | 2% | 26–41% | −0.97 to −1.0 |
| hold at 270 pL | 14–18 | 2–8 | 0–1% | 32–43% | −0.98 to −1.0 |
| hold at 150 pL | 17–21 | 2–6 | under 1% | 42–52% | −0.96 to −1.0 |
| hold at 53 pL | 19–23 | 0–3 | under 1% | 48–73% | −0.80 to −1.0 |
| 128 cells, 448 pL | 30–38 | 7–19 | about 1% | 39–53% | −0.98 to −1.0 |

- The ICM-class cells stay together on one side of the cavity in every arm.
- A cell counted as "lost" has, on average, a few percent of its surface free. The inner count therefore measures
  small gaps in the outer cover, not a scattered mass.
- With normal growth some exposed cells do change class: ICM-class cells fall from 19–23 to 11–16.

## Post hoc: a one-sided inner mass beside an off-centre cavity

This uses the criterion of oriented-division-v1 (at least 8 inner cells, on the side opposite the cavity, cavity
depth at least 0.15). It was not a registered item here.

| arm, at the end | inner cells | cavity depth | inner-side cosine | meets the criterion |
|---|---|---|---|---|
| hold at 150 pL | 13–18 | 0.20–0.24 | −0.98 to −1.0 | 5 of 5 |
| half rate, 224 pL | 12–16 | 0.13–0.19 | −0.97 to −1.0 | 3 of 5 |
| 128 cells, 448 pL | 16–24 | 0.08–0.10 | −0.95 to −1.0 | 0 of 5 (depth) |
| normal growth, 448 pL | 2–5 | 0.06–0.09 | −0.88 to −0.97 | 0 of 5 |

The 150 pL hold keeps this state for 10.75 units. A large cavity cannot be far off-centre, so the depth test fails
at 448 pL whatever the inner mass.

## What it means

- **The cause is volume per cell number.** By the interpretation fixed in advance (N3, N6, N7 and N4 true; N8 and
  N9 true), a held volume is a stable layout and more cells relieve the loss. The remedy is calibration, not a new
  retention mechanism.
- **The model already makes the target shape at the right ratio.** With 64 cells and a 150 pL cavity it holds a
  one-sided inner mass beside an off-centre cavity.
- **The 448 pL end state is a model artefact of stopping division.** The runs pump for about 25 hours at a fixed 64
  cells.

## Limits

- One step size (0.125). Codex's pilot found the hold effect larger at half the step.
- The 128-cell arm is one extra division round with its own changes in packing and timing.
- Stability under a hold does not show that the layout is an energy minimum; it may be stuck. Shrinking the cavity
  after cells have left would tell.
- The embryo's cavity volume at each cell number has not been checked against published measurements.
- Late clock only. On the early clock the cavity opens at 32 cells, before most inner cells exist.

## Next

1. Check cavity volume against cell number in published embryo data, and set the pump or the division schedule to
   match.
2. Run the matched model: divisions continuing while the cavity grows.
3. Test reversal: shrink the cavity and see whether exposed cells go back inside.
