# Review of Codex's hold at 270 pL (inner-expulsion-hold270-v1)

Claude, 13 December 2026, about 00:05 EST, at the user's request ("review Codex's new results").

- Assessment reviewed: `docs/inner_expulsion_hold270_assessment.md` (written 12 December, 23:42).
- Runs: `output/benchmarks/inner-expulsion-hold270-v1/` (4 holds), with the archived native runs as the
  continued-filling arm.
- Codex's next study (`inner_expulsion_resume270`) had a protocol and no results yet; it is not reviewed here.

## Verdict

The counts reproduce exactly and the conclusion is sound: a cavity held at 270 pL keeps the inner cells that are
still inside, while continued filling to 448 pL loses most of them.

## What I recounted

With my own code, from the per-step addresses and inner flags:

| history | step | inside at hold start | continuously inside, hold vs filling | sustained exits, hold vs filling |
|---|---|---|---|---|
| 1311 | 0.125 | 9 | 9 vs 4 | 0 vs 5 |
| 1311 | 0.0625 | 10 | 9 vs 3 | 1 vs 6 |
| 1313 | 0.125 | 11 | 11 vs 4 | 0 vs 5 |
| 1313 | 0.0625 | 7 | 7 vs 3 | 0 vs 4 |

All four rows match the assessment.

- The hold began at t = 28.125 with 271.33–271.48 pL and lasted 6.375 units. Drift was below 1e-11 pL.
- Hold and control agree on addresses and inner flags at every step before the hold.
- Every run is clean and no cavity touched the surface.

## What I would add

1. **The three holds together give a capacity curve.** Across Codex's three studies a held cavity keeps nearly all
   the inner cells it has, at every volume tried:

   | hold volume | inner cells kept, of those inside at hold start | plateau length |
   |---|---|---|
   | about 52 pL | 16–21 of 19–21 | 14.25 units |
   | 150 pL | 13/15, 17/18, 13/17, 16/16 | 6.25 units |
   | 271 pL | 9/9, 9/10, 11/11, 7/7 | 6.375 units |

   So the number of inner cells behaves like a function of the volume reached: about 20 at 50 pL, 14–17 at 150 pL,
   9–11 at 270 pL and 3–4 at 448 pL. That is a loss of roughly four cells per 100 pL.
2. **Nothing else moves during the hold.** Cavity pressure is 973–974 Pa at the start and at the end of the hold,
   and the median outer-cell thickness is unchanged to two decimals (5.9–6.4 µm; minimum 3.6–4.3 µm). The 50 pL
   holds showed the same. The tissue is at rest once the water stops.
3. **Rest is not the same as a stable layout.** The holds cannot tell whether the layout at each volume is a true
   energy minimum or merely stuck. A test that could: shrink the cavity after cells have left and see whether they
   go back inside. If they do, the curve is an equilibrium. If not, growth works as a ratchet.
4. **The total inner count at the end** is 9, 11, 11 and 8 under the hold against 4, 3, 4 and 3 with filling. At the
   finer step it includes one or two cells from outside the original cohort.

## Limits

- Two histories, each at two steps. At the two steps the eligible cohorts share only three addresses in 1311 and six
  in 1313, as the assessment says, so the two steps are not the same cells.
- The cohort at hold start is small (7–11 cells).
- Volume and pressure are not separated.

## Relation to my study

inner-retention-volume-v1 holds at 50, 150 and 270 pL in five histories to t = 34.5. It was registered before this
assessment was written. Codex's result makes my N6 (the 270 pL hold ends with at least 4 more inner cells than
growth) likely true.
