# Emergent commitment (`emergent-commitment-v1`): assessment

Registered 9 Dec 2026 about 10:57 EST, finished about 11:59 EST. All 105 runs complete. Independent verifier
matches `summary.json`. Forecasts: 9 of 10 on the right side, Brier 0.132 (no outcome pilot; forecasts rested
on an offline replay). Protocol `docs/emergent_commitment_protocol.md`; runner
`benchmarks/emergent_commitment.py`; verifier `reviews/2026-12-09-claude-emergent-commitment-verify.py`.
Couplings on: moving cells, lens-law water, cavity as a pocket body, ligand compartment. GPU gradient.

## Result

With the same rule and constants in every cell, a commitment memory diluted at division gives cells of one
founder different commitment times, and a partial response to a block from about 80 cells. The first two
success criteria are met. The third is not: the stage response is better than identical cells without dilution
only for the halved memory (11.0 against 14.4 points), and no variant ties the assigned spread (7.2).

| Arm | Commitment-time spread (units) | Within founder | Commitment times | Effect error (points) |
|---|---|---|---|---|
| Identical, no dilution (earlier) | 0.2–0.9 | 0.1–0.4 | — | 14.43 |
| d50t8: halved, time 8 | 1.29 | 1.13 | 15.3–21.3 | 11.01 |
| d100t8: reset, time 8 | 1.96 | 1.83 | 15.4–22.1 | 15.15 |
| d100t12: reset, time 12 | 1.95 | 1.82 | 18.1–24.9 | 23.75 |
| Assigned spread, reference (earlier) | 3.5–5.2 | 3.0–4.9 | — | 7.22 |

| Litter (treated from) | Observed treated | d50t8 | d100t8 | d100t12 | Reference |
|---|---|---|---|---|---|
| 041114_R5 (37.5 cells) | 0.974 | 1.000 | 1.000 | 1.000 | 0.981 |
| 072814_R3P (about 44) | 0.815 | 1.000 | 1.000 | 1.000 | 0.866 |
| 032514_R4 (about 80) | 0.561 | 0.681 | 0.806 | 1.000 | 0.653 |
| 051514_R3 (about 80) | 0.740 | 0.809 | 0.850 | 1.000 | 0.662 |

Control is 0.475 at every window end in every variant (history 1312 ends 24:40, the others 32:32).

## What the numbers show

1. **The spread is real and within founders.** 1.1 units (halved) to 1.8 (reset), against 0.1–0.4 without
   dilution. It is a third to a half of the assigned spread, as the replay forecast.
2. **The response at about 80 cells is partial** in d50t8 and d100t8, and differs between the two litters in
   the right direction (the shorter window converts fewer cells).
3. **Dilution delays as well as spreads.** No cell commits before t = 15.3, because every cell's memory is cut
   at its last division (t = 9.6 to 16.6). The litter treated from about 44 cells therefore converts completely
   (1.00 against 0.815 observed); embryos already hold about a fifth of cells there. This is the main error.
4. **A stronger cut or a slower memory makes it worse.** Reset pushes commitment later (15.15 points); time 12
   leaves every cell uncommitted at 80 cells (23.75, the switch-like failure).
5. **No undecided cells at any window end**, as in the reference; embryos keep 2–28%.

## Forecasts

| | Statement | Probability | Outcome |
|---|---|---|---|
| E1 | All 105 runs complete | 0.85 | true |
| E2 | d100t8: spread at least 1.5 | 0.65 | true (1.96) |
| E3 | d50t8: within-founder spread at least 1.0 | 0.60 | true (1.13) |
| E4 | d100t8: partial response in both litters from about 80 cells | 0.65 | true (0.806, 0.850) |
| E5 | d100t8: effect error below 14.43 | 0.65 | false (15.15) |
| E6 | Some variant at most 10.22 | 0.40 | false (best 11.01) |
| E7 | Every variant: treated at least 0.95 from 37.5 cells | 0.80 | true |
| E8 | Every variant: control within 0.05 of 0.494 | 0.70 | true (0.475) |
| E9 | Some variant leaves at least 2% undecided at a window end | 0.15 | false |
| E10 | d100t12 better than d100t8 | 0.40 | false |

## Frozen predictions, not scored

Effect in the late R4 / late R6 windows: d50t8 0.009 / 0.000; d100t8 0.128 / 0.000; d100t12 0.481 / 0.194.
(Reference: about 0.1.) Late litters stay closed.

## Conclusions

- Commitment-time differences within a clone can emerge from development under one rule: the division order
  supplies them. This is the first identical-rule variant that does.
- It does not replace the assigned spread. The emergent spread is too narrow and starts too late: the early
  tail (cells committed by 44 cells) is missing. Under the fixed criteria this is a partial result, and the
  reference stays as frozen.
- The limit is structural here: division stops at 64 cells, so division timing can spread commitment only over
  t = 9.6 to 16.6, and a memory cut at division cannot commit before the last division. Division beyond 64
  widens the late side only; it cannot supply the early tail.

## Limits

Three variants; five histories; one-sided memory; division order set by the history seed, not by cell state;
two-clock timing; dilution at division is an assumed property; the calibration litters cannot rank models
within about 3 points.
