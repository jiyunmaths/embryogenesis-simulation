# Gain stage response (`gain-stage-response-v1`): assessment

Registered 9 Dec 2026 08:34 EST, finished about 08:54 EST. Qualified: 35 of 35 runs complete. Independent
verifier matches `summary.json`. Forecasts: 8 of 10 on the right side, Brier 0.156.
Protocol `docs/gain_stage_response_protocol.md`; runner `benchmarks/gain_stage_response.py`; verifier
`reviews/2026-12-09-claude-gain-stage-response-verify.py`.

Couplings on in every run: moving cells, lens-law water, cavity as a pocket body with the shell envelope,
cavity ligand compartment without decay, w15 commitment. Energy gradient on the GTX 1080 Ti (declared).

## Result

Raising the sensing gain to 1.30 repairs the untreated split and breaks the stage response. The effect error
rises from 7.22 to 20.89 points, well above the noise floor (about 7) and above the exposure-hours baseline
(13.78). The gain that matches the control number is rejected by the treated arms.

| Litter (cells at start) | Observed control / treated / effect | Gain 1.30 | w15 at gain 1 |
|---|---|---|---|
| 041114_R5 (37.5) | 0.286 / 0.974 / 0.688 | 0.431 / 0.703 / 0.272 | 0.494 / 0.981 / 0.487 |
| 072814_R3P (46) | 0.419 / 0.815 / 0.396 | 0.431 / 0.628 / 0.197 | 0.494 / 0.866 / 0.372 |
| 032514_R4 (82.5) | 0.400 / 0.561 / 0.161 | 0.431 / 0.516 / 0.084 | 0.494 / 0.653 / 0.159 |
| 051514_R3 (77.3) | 0.509 / 0.740 / 0.231 | 0.431 / 0.519 / 0.088 | 0.494 / 0.662 / 0.169 |
| Effect error (points) | | 20.89 | 7.22 |
| Mean control error (points) | | 6.66 | 9.79 |

## What the numbers show

1. **The control improves as expected.** 0.431 at every window end; mean control error 6.7 points against 9.8.
2. **Every treated arm converts too few cells.** In the litter treated from 37.5 cells the block gives 0.70
   NANOG-high (38–54 of 64 by history) where embryos give 0.97 and gain 1 gave 0.98. The effect is too small
   in all four litters, by 8 to 42 points.
3. **The reason is earlier commitment.** At gain 1.30 only 18% of cells are undecided at the 37.5-cell start,
   against 58% at gain 1. More cells are GATA6-high early, the memory builds on GATA6, and those cells no
   longer convert when the signal is removed. Final settling of the last cells is later at gain 1.30, but most
   GATA6 cells commit sooner. (Mechanism read from the undecided fractions; not separately tested.)
4. **The response is still graded with stage** (effects 0.27, 0.20, 0.08, 0.09, then 0.07 and 0.04 in the late
   windows), but compressed to about 40% of the observed size.
5. **History spread is larger than at gain 1**: treated counts in the early litter range from 38 to 54.

## Forecasts

| | Statement | Probability | Outcome |
|---|---|---|---|
| R1 | All 35 runs complete | 0.85 | true |
| R2 | Control within 0.40–0.46 at all four window ends | 0.80 | true (0.431) |
| R3 | Effect error below 13.78 | 0.60 | false (20.89) |
| R4 | Effect error below 7.22 | 0.35 | false |
| R5 | Partial response in both 64–90-cell litters | 0.65 | true (0.516 and 0.519 against control 0.431) |
| R6 | Treated at least 0.95 in the 37.5-cell litter | 0.75 | false (0.703) |
| R7 | Mean control error below w15's | 0.80 | true (6.66 against 9.79) |
| R8 | Every error within 10 points | 0.03 | false |
| R9 | 46-cell litter effect within 0.10 of observed | 0.45 | false (error −0.199) |
| R10 | Late R6 effect below 0.15 | 0.70 | true (0.044) |

I expected the early block to convert nearly all cells (R6, 0.75) because final settling is later at this
gain. That reasoning was wrong: commitment follows GATA6 level, which rises earlier at higher gain.

## Frozen predictions, not scored

Late R4 window: effect 0.066. Late R6 window: 0.044. Late litters stay closed; these are not blind to
direction.

## Conclusions

- A uniform gain cannot fix the control and keep the stage response with this commitment rule. The control
  fraction and the timing of commitment are coupled through GATA6.
- w15 at gain 1 remains the best coupled variant on the calibration litters.
- A change that lowers the NANOG share without raising early GATA6 (for example acting after commitment, or on
  the clonal structure itself) is what the control would need; none is proposed here.

## Limits

One gain, one commitment setting, five histories. The gain has no claimed biological route. The model scores
all 64 cells and stops dividing at 64. The commitment spread is imposed.
