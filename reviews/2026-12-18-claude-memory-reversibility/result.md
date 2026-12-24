# Memory reversibility, cheap per-cell test: result

18 Dec 2026, about 20:50. Predictions: `prediction.md` (sha256 `17dd9324…5494`, written 20:32; its header says "about 19:50", which is a typo, and the hash was taken at 20:32 before any block replay). Code: `replay.py`, `validate.py`, `scan.py`, `table.py`, `shares.py` in this folder; outputs `validate-output.txt`, `scan.json`, `table-output.txt`, `shares-output.txt`. Run once, nothing rescued. No 3D run, no change to the frozen configuration.

## What was done
Per-cell replay of the frozen circuit from the archived t = 21.5 states of histories 1501–1505 (late-dose study), with the same ODE, clock, inheritance draw and memory update as Codex's replay (`benchmarks/late_fgf4_commitment_replay.py`, not edited). Geometry and division follow the archived frames to t = 27; the last frame is held to t = 34 (the embryo's 20 h exposure). Block = signal gain 0, so a cell reads only strength x memory. Memory law varied one term at a time: strength, ceiling, or a memory-independent fade.

Check on the replay itself: it reproduces the archived labels of the control and late-half-dose runs in all ten cases with at most 2 differing cells in any frame (`validate-output.txt`; the two differences at t = 27 are 1505 control, from using equal first-cut volumes). It runs in under a second per history.

## Results (pooled over five histories, 71 established GATA6-high ICM families)

| Law | Families lost, t 27 | Families lost, t 34 | PrE share change at t 34 (points) | Control / late-half families lost |
| --- | --- | --- | --- | --- |
| frozen | 4 (5.6%) | 4 (5.6%) | -5.6 [-16 to 0] | 0 / 0 |
| strength 2.4 / 2.3 / 2.2 | 9 / 9 / 44 | 12.7% / 47.9% / 91.5% | -8.6 / -22.6 / -29.6 (t 27) | 0 / 0 |
| ceiling 0.8 / 0.75 / 0.7 | 6 / 8 / 57 | 8.5% / 83% / 86% | -6.6 / -39.5 / -39.5 | 0 / 0 |
| fade 20 / 10 / 6 / 4 / 3 / 2 units | 4 / 6 / 14 / 23 / 28 / 38 | 5.6% / 25.4% / 36.6% / 42.3% / 47.9% / 67.6% | -5.6 / -12.6 / -16.6 / -19.5 / -22.0 / -30.0 | 0 / 0 for all |

(The share change compares the block at t 34 with the archived control at t 27, since the control was not run past 27; the t 27 comparison against the same frame gives -5.6, -6.6 and -10.6 for frozen, ceiling 0.8 and fade 6, and is in `table-output.txt`.)

## Findings
1. **The frozen model's late-block response is not 2.1 points; it is about 5 to 6 points on average and varies by history.** Replay of the frozen law gives -5.6 (histories 1501–1505: 0, -5.0, 0, -7.1, -15.8 at t 27). The archived 3D late-MEK runs give -2.0, -5.9, +6.9 and -12.6 for 1501, 1502, 1503 and 1505 (1504's branch failed its conservation gate). The replay therefore reproduces the 3D pattern history by history within the geometry noise, and the "2.1 versus 13.7" figure is the 1501 history alone. History 1505 already loses 12.6 to 15.8 points, close to the embryo figure. With history-to-history spread of about 7 points, the five-history mean has a standard error of about 3, so the 13.7-point embryo number is roughly 2.7 standard errors from the frozen mean, before counting the unknown litter noise in the embryo figure. The under-response is real but smaller than I and Codex have been quoting. I did not re-derive the 13.7 here; the contest score file holds only the EPI fraction (R4 +6.6 points, R6 +9.1).
2. **Why the frozen model barely responds: the memory is self-sustaining, not slow.** Median memory time is 0.5 units, so memory rebuilds within about a unit while GATA6 stays high, and 3 x memory alone keeps S above the fold at 2.09. Only the 4 of 71 families with weak memory at t 21.5 reverse under full block. How fast memory builds or relaxes is not what limits reversal.
3. **Strength and ceiling give cliffs, not a graded response.** Ceiling 0.8 loses 8.5% of families and 0.75 loses 83% at t 34 (11% at t 27: the step also moves in time, near the fold). Strength 2.4, 2.3 and 2.2 give 13%, 48% and 92%. A response of about 22% sits inside a window of roughly 0.1 in strength, so such a setting would be a fine-tuned knife edge.
4. **A leak that acts independently of GATA6 gives a graded response.** The 22% family loss (PrE -12.6 points, close to -13.7) is reached at a fade time near 10 units (16 h at 1.6 h per unit) at the embryo's 20 h horizon. Shorter fade times overshoot: 6 units gives -16.6, 3 units gives -22.
5. **The fade does not reproduce the embryo's pattern of change.** At fade 10 the PrE loss goes to EPI (+11.1) with only +1.5 unresolved. The embryo shows EPI +6.6 against PrE -13.7, so about half of the lost PrE cells end up neither marker-high. The model's switch is too decisive for that, which is the near-deterministic switch already named as gap 1.
6. **The control and late-half-dose constraints do not discriminate.** No law on the grid loses any family in the control or late-half-dose input (0 of 71 in all 21 laws), because 1.15 x raw FGF4 alone exceeds the fold. So the two constraints I planned to use as gates cannot narrow the memory.
7. **The embryo data cannot fix the fade time.** A three-litter embryo number with unknown litter noise, against a model spread of about 7 points between histories, leaves fade times from roughly 4 units to very long within about one to two standard errors. Even a perfect embryo number would pin it to within about a factor of three.

## Prediction scorecard (written before any block replay)
1. Frozen loses at most 9, probably 0 to 4 (under 6% pooled at t 34): held (4, 5.6%).
2. Strength and ceiling are step functions: held in shape. Ceiling threshold missed: collapse begins near 0.77 to 0.8, not 0.70, because GATA6-high cells sit at about 0.9 of the memory plateau.
3. Fade is graded, and at least one grid value gives 15 to 30%: held (fade 10 gives 25.4%). The location was wrong: I predicted 22% near 3.6 units, but the 22% point is near 10, 2.8 times longer (I left out the plateau factor and the time to relax).
4. Control and late-half loss at most 3%: held (0), but not informative (finding 6).
5. Only a leak gives a graded response: held on this grid.

## What this changes
- **Gap 1 (fate hysteresis), keeping side:** the frozen memory has no leak, so established fate cannot be reversed. The late-MEK data point toward a leak of about a day (16 h), but only weakly (finding 7). Under the freeze, a fade is not adopted: it would be fitted to this one result, and no second result it was not chosen against is available here. R6 cannot serve as one: its two litters have effects of +24 and -5.7 points.
- **The reflection and review files** that quote "2.1 versus 13.7" should say that this is history 1501 and that the five-history frozen figure is about -5.6. I have not edited those files; the correction is noted here and in memory.
- **Next gates, in order:** (a) the formation side: does a fade of this size leave the dose cliff (0.694) and the half-Gata6 pass unchanged? A single-cell calculation of the fold with a memory ceiling answers this without a 3D run. (b) An independent measurement of how long committed fate persists after MEK release or block, from the literature; that would turn a fitted fade into a measured one. (c) Only then a 3D run, and only if (a) and (b) leave a fade standing.

## Limits
Geometry and division fixed at the archived frames, so cells cannot move in or out of the ICM class under block (the 3D runs show 1503 changing from 28 to 23 inner cells); daughters use equal first-cut volumes; the control after t 27 is the t 27 frame; fade values were scanned on a coarse grid with 5 histories.
