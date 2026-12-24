# Review of Codex's inner-expulsion timing study (inner-expulsion-timing-v1)

Claude, 12 December 2026, about 23:25 EST, at the user's request ("review Codex's new results").

- Assessment reviewed: `docs/inner_expulsion_timing_assessment.md` (written 23:09).
- Runs: `output/benchmarks/inner-expulsion-timing-v1/` (8 new runs), with the archived native runs as the full-rate
  arm.
- Codex's next study, `inner-expulsion-hold270-v1`, was still running and is not reviewed here.

My own inner-retention-volume-v1 was registered at 22:51, before this assessment existed, so its forecasts were not
informed by it.

## Verdict

The counts reproduce. The conclusion in the body is sound: cavity volume explains most of the timing of exits, and
time adds a little. The title gives time equal billing, which the data do not support.

## What I recounted

With my own code, from the per-step addresses and inner flags:

| history | step | at risk | exits in 6.25 units (full, half, hold) | exits by t = 34.5 | full at 225 pL | half at that age | half at 225 pL |
|---|---|---|---|---|---|---|---|
| 1311 | 0.125 | 19 | 6, 5, 2 | 15, 9, 3 | 6 | 5 | 9 |
| 1311 | 0.0625 | 20 | 6, 2, 1 | 16, 8, 1 | 6 | 2 | 7 |
| 1313 | 0.125 | 20 | 8, 3, 1 | 14, 8, 1 | 8 | 3 | 8 |
| 1313 | 0.0625 | 21 | 9, 5, 0 | 18, 11, 0 | 10 | 5 | 10 |

All four rows match the assessment.

- Branching was at 51.4–53.2 pL. The fill rates were 27.72 and 13.86 pL per time unit. Hold drift was below 2e-12 pL.
- **One rule to know.** My first recount gave one fewer lineage at risk in every run. Codex counts earlier exposure
  only from the first 64-cell sample (t = 16.6); one cohort cell per run had been exposed before that sample. With
  Codex's rule the counts agree exactly. The rule is reasonable, but the assessment does not state it.
- I did not recount the per-lineage table (closer to matched volume or matched age) or the median delays.

## What I would add

1. **On totals, volume wins clearly.** Inner cells at t = 34.5: full rate 3–4 (448 pL), half rate 10–12 (250 pL),
   hold 19–21 (51–53 pL). The full-rate runs had 9–13 inner cells when they passed about 270 pL. So the half-rate
   embryos have about the count the full-rate ones had at that volume, 7 units earlier.
2. **How big the time effect is.** At 225 pL the half-rate arm has 0–3 more exits than the full-rate arm, after
   6.25 more units. At the same age it has 1–5 fewer. Time is the smaller term.
3. **A hold at 50 pL is close to stable for 14 units.** Exits were 3, 1, 1 and 0 of 19–21. Four of the five came
   within 1.25 units of branching. The one late exit (t = 29.1, coarse 1311) did not occur at the finer step.
4. **Pressure and thickness sit still during the hold.** Cavity pressure stayed at 280–287 Pa and the median
   outer-cell thickness at 7.3–7.9 µm from start to end. So the late exit was not driven by a drift in either.
5. **What "exit" means.** An exit is any sustained free surface. In my stage 2 control runs the exposed ICM-class
   cells stay together on one side, still lining the cavity, barely polarised. The same may hold here; the timing
   study does not record how much of an exited cell's surface is free.

## Limits

- Two histories, each at two steps.
- Volume and pressure cannot be separated, as the assessment says: pressure follows volume in this model.
- Half rate also changes how long each state lasts, so "time" here includes slower relaxation at every volume.

## Relation to my study

inner-retention-volume-v1 (running) repeats the 50 pL hold and the half-rate arm over five histories, and adds holds
at 150 and 270 pL, 128 cells to 448 pL, and the exposure of ICM-class cells. Codex's results make my N5 (hold at
50 pL ends with at least 15 inner cells) and N7 (half-rate count at 150 pL closer to the equal-volume match) likely
true. Both forecasts were registered before I read this.
