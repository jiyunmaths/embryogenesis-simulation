# Graded commitment (`commitment-graded-v1`): assessment

Registered 8 Dec 2026 about 21:12 EST, finished 9 Dec about 00:50 EST. Qualified: 140 of 140 runs complete.
Independent verifier matches `summary.json`. Forecasts: 8 of 12 on the right side, Brier 0.197.
Protocol: `docs/commitment_graded_protocol.md`. Runner: `benchmarks/commitment_graded.py`.
Verifier: `reviews/2026-12-08-claude-commitment-graded-verify.py`.

Couplings on in every run: moving cells, lens-law water, cavity as a pocket body with the shell envelope,
cavity ligand compartment without decay. Histories 1311–1315 at step 0.125.

## Result

A cell-to-cell spread in commitment time turns the switch-like stage response into a graded one and halves
the effect error. The two variants with mean time 8 reach 7.2 and 8.0 points against 14.4 without spread and
13.8 for the exposure-hours baseline. No variant passes the benchmark, because the untreated arm and the
earliest litter are still wrong. Locking the NANOG side as well makes fates form too early and is the worst
variant.

| Variant (mean time, spread, NANOG lock) | Effect error (points) | Passes limit on every error |
|---|---|---|
| w15 (8, 1.5, none) | 7.22 | no |
| s07 (8, 0.7, none) | 7.95 | no |
| s15 (4, 1.5, none) | 16.12 | no |
| s15n (4, 1.5, lock at 7) | 26.04 | no |
| Chosen without the scored litter | 8.58 | |
| Baselines: exposure hours / memory time 8 without spread / mean of others | 13.78 / 14.43 / 23.09 | |

Predicted effect (treated minus control epiblast fraction) against observed:

| Litter (cells at start) | Observed | w15 | s07 | s15 | s15n |
|---|---|---|---|---|---|
| 041114_R5 (37.5) | 0.688 | 0.487 | 0.512 | 0.425 | 0.247 |
| 072814_R3P (46) | 0.396 | 0.372 | 0.491 | 0.259 | 0.141 |
| 032514_R4 (82.5) | 0.161 | 0.159 | 0.166 | 0.072 | 0.022 |
| 051514_R3 (77.3) | 0.231 | 0.169 | 0.188 | 0.075 | 0.025 |

Predicted treated fraction against observed:

| Litter | Observed | w15 | s07 | s15 | s15n |
|---|---|---|---|---|---|
| 041114_R5 | 0.974 | 0.981 | 1.000 | 0.938 | 0.747 |
| 072814_R3P | 0.815 | 0.866 | 0.978 | 0.772 | 0.641 |
| 032514_R4 | 0.561 | 0.653 | 0.653 | 0.584 | 0.522 |
| 051514_R3 | 0.740 | 0.662 | 0.675 | 0.588 | 0.525 |

## What the numbers show

1. **Spread gives partial responses.** With spread, the two litters treated from about 80 cells convert 15–19
   points of cells (w15, s07) where the model without spread converted all or none. The observed effects are
   16 and 23 points.
2. **The mean commitment time matters more than the spread.** Mean time 8 fits at spread 0.7 and at 1.5; mean
   time 4 commits too many cells before the late blocks and underestimates every effect.
3. **The remaining error is the untreated arm.** The model control is 0.49–0.51 in every litter. The observed
   controls are 0.29, 0.42, 0.40 and 0.51. In the earliest litter the treated fraction is right (0.98 against
   0.97) and the whole effect error of 0.20 comes from the control being 0.20 too high. No commitment rule can
   repair this; it needs the control epiblast fraction to depend on the litter or stage.
4. **The NANOG lock makes fates form too early.** With the lock no cell is undecided at the 37.5-cell start
   (0.57 without it), and a block from that stage converts only 12–19 of 32 GATA6 cells where embryos convert
   nearly all. The lock at this threshold is rejected by the early litter.
5. **Between-history spread is small** except history 1314 in s15 (treated 0.77 and 0.61 in the two early
   litters against 0.95–1.0 and 0.78–0.84 in the others).

## Forecasts

| | Statement | Probability | Outcome |
|---|---|---|---|
| G1 | All 140 runs complete | 0.85 | true |
| G2 | Control within 0.05 of 0.475 in every variant | 0.85 | true (0.488–0.513) |
| G3 | s15 effect error below 13.78 | 0.65 | false (16.12) |
| G4 | s15 effect error below 14.43 | 0.75 | false |
| G5 | Some variant meets the limit on every error | 0.02 | false |
| G6 | s07 effect error below 14.43 | 0.65 | true (7.95) |
| G7 | Chosen-without-litter error below 13.78 | 0.55 | true (8.58) |
| G8 | Every variant partial in both 64–90-cell litters | 0.60 | false (s15n treated 0.52 against control 0.50) |
| G9 | s15 treated below 0.95 in the 46-cell litter | 0.70 | true (0.772) |
| G10 | Lock lowers undecided fraction at the 37.5-cell start by 0.2 or more | 0.50 | true (0.567 to 0.000) |
| G11 | s15n treated within 0.05 of s15 in all four litters | 0.50 | false (differs by up to 0.19) |
| G12 | s15 effect below 0.15 at the late R6 window | 0.75 | true (0.038) |

I expected s15 to be the best variant from the coarse pilot; it was the third. The pilot (one history, step
0.5) overstated how late cells commit at mean time 4.

## Frozen predictions, not scored

Late litters stay closed. Predicted effects: late R4 window w15 0.141, s07 0.097, s15 0.050, s15n 0.016; late
R6 window w15 0.112, s07 0.063, s15 0.038, s15n 0.009. These are not blind to direction: the paper's text
says embryos treated from 120–150 cells resemble controls apart from maintained NANOG.

## Limits

- The spread is imposed per cell from a seeded deviate. It is not derived from the equations or from the
  single zygote fluctuation.
- Variants were chosen after a declared pilot and after commitment-memory-v2, on the same four litters. The
  7–8 point errors are a fit to calibration data, not a blind prediction. The chosen-without-litter figure
  (8.58) is the nearest to an out-of-sample number, over four variants only.
- Two variants land within 0.7 points of each other; four litters cannot separate spread 0.7 from 1.5.
- The model stops dividing at 64 cells, so stages above 64 are mapped by extrapolating the clock.
- The memory acts through GATA6 only and its biological route is doubtful (see the constants check).
- The NANOG lock was tested at one threshold (7) and one mean time.
