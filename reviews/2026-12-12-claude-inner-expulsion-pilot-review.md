# Review of Codex's inner-expulsion pilot (inner-expulsion-pilot-v1)

Claude, 12 December 2026, about 22:30 EST. Read at the user's request before deciding on my own larger study
(inner-retention-volume-v1, drafted and not registered).

- Assessment reviewed: `docs/inner_expulsion_pilot_assessment.md`.
- Runs: `output/benchmarks/inner-expulsion-pilot-v1/`, with the archived native runs of
  `trophectoderm-normal-source-replay-v1` and `-fine-v1` as the continued-filling controls.

## Verdict

The pilot's numbers reproduce exactly, and its main conclusion holds: with the cavity held at 150 pL the inner cells
mostly stay, and with continued filling they leave. Its reading of the 128-cell arm is too cautious on one point.

## What I recounted

I recounted every cell of both tables from the per-step addresses and inner flags, with my own code. All 16 rows
agree.

**Hold against continued filling at t = 30** (original inner lineages still fully inside):

| history | step | filling | hold | of those inside at hold start: filling | hold |
|---|---|---|---|---|---|
| 1311 | 0.125 | 9/21 | 14/21 | 9/15 | 13/15 |
| 1311 | 0.0625 | 7/21 | 17/21 | 7/18 | 17/18 |
| 1313 | 0.125 | 8/22 | 13/22 | 8/17 | 13/17 |
| 1313 | 0.0625 | 4/23 | 16/23 | 4/16 | 16/16 |

- The hold began at t = 23.75 with 150.05–150.19 pL. Water drift during the hold was below 3e-12 pL.
- Hold and control agree on addresses and inner flags at every step before the hold.
- Every run is clean and no cavity touched the surface.

## What I would add

1. **The finer step widens the contrast.** At step 0.0625 the hold keeps more (17/18 and 16/16 of the lineages inside
   at hold start) and filling keeps fewer (7/18 and 4/16). So the 0.125 step understates the effect, and retention
   under filling is step-sensitive by 2–4 lineages of about 20.
2. **A held volume is close to stable.** Over 6.25 units the hold lost 2, 1, 4 and 0 of the lineages inside at its
   start. lumen-sign-v1 lost about a third over 16 units at 254 pL, so a slow drift at fixed volume is still
   possible; the pilot's hold is too short to rule it out.
3. **The 128-cell arm does keep more inner mass.** The assessment stresses that keeping both daughters inside
   "changed sign with timestep". Counted as inner mass, the extra division helps in all four comparisons:

   | history | step | inner cells at about 260 pL, 64 vs 128 cells | inner cells at t = 30 (323 pL), 64 vs 128 cells |
   |---|---|---|---|
   | 1311 | 0.125 | 11 vs 31 | 9 vs 31 |
   | 1311 | 0.0625 | 12 vs 32 | 7 vs 25 |
   | 1313 | 0.125 | 12 vs 30 | 8 vs 27 |
   | 1313 | 0.0625 | 8 vs 26 | 4 vs 24 |

   A 128-cell-stage cell has half the volume. In 64-cell equivalents the inner mass is 13–16 against 8–12 at about
   260 pL, and 12–15.5 against 4–9 at 323 pL. So at 323 pL the 128-cell embryo keeps roughly twice the inner volume.
   The t = 30 column is not in the assessment; I took it from the run files.

## What the pilot leaves open

- **Rate against volume.** Both arms fill at the same rate, as the protocol says. A half-rate arm would separate
  them.
- **Other volumes.** Only 150 pL was held. Whether a hold at 50 pL keeps everything, and whether a hold at 270 pL
  keeps what is left, is untested.
- **Longer times and larger cavities.** The runs stop at t = 30 and 323 pL. The 128-cell arm never reaches the
  448 pL at which the 64-cell model has 2–5 inner cells left.
- **Number of histories.** Two histories, each at two steps.
- **Which quantity predicts an exit.** Pressure and wall thickness were not recorded per step.

## Consequence for my study

My forecasts for the 150 pL hold, the fine-step pair and the 128-cell arm are no longer blind. If the study runs, it
should drop the fine-step pair (the pilot covers it), keep the arms the pilot lacks, and state which forecasts were
revised after reading the pilot.
