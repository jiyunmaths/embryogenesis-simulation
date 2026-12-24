# Division to 128 cells (`division-128-v1`): assessment

Registered 9 Dec 2026 about 12:35 EST, finished about 13:26 EST. All 35 runs complete. Independent verifier
matches `summary.json`. Forecasts: 10 of 11 on the right side (D10, given 0.40, came out true), Brier 0.111;
informed by a declared coarse pilot. Protocol `docs/division_128_protocol.md`; runner
`benchmarks/division_128.py`; verifier `reviews/2026-12-09-claude-division-128-verify.py`.
Couplings on: moving cells, lens-law water, cavity as a pocket body, ligand compartment. GPU gradient.

## Result

The reference model runs cleanly through a seventh division round. The 64-cell state is unchanged, every
lineage passes its fate to all its descendants, one cavity forms as before, and the stage response is the same
within noise. Division to 128 cells is qualified for later studies (`extra_division_rounds=1`).

| History | Labels at 64 cells equal reference | NANOG-high at 64 → at 128 | Undecided at end | Cavity at end (pL) | Lead share | Inner cells at end |
|---|---|---|---|---|---|---|
| 1311 | yes | 32 → 64 | 0 | 170 | 1.0 | 34 |
| 1312 | yes | 32 → 64 | 0 | 168 | 1.0 | 36 |
| 1313 | yes | 30 → 60 | 0 | 169 | 1.0 | 35 |
| 1314 | yes | 32 → 64 | 0 | 172 | 1.0 | 34 |
| 1315 | yes | 32 → 64 | 0 | 174 | 1.0 | 33 |

- 320 of 320 decided 64-cell cells keep their label in both daughters. No cell changes fate during or after
  the extra round in the untreated model.
- Cell counts at the window starts are 36, 44, 80, 84, 104 and 128, as the stage map assumed.
- Inner cells rise from 11–16 at 60 cells to 33–37 at 128.
- The cavity reaches 168–174 pL at t = 34.5 (reference stopping at 64 cells: about 155 pL).

| Litter (cells at start) | Observed control / treated / effect | Predicted | Reference at 64 cells |
|---|---|---|---|
| 041114_R5 (36) | 0.286 / 0.974 / 0.688 | 0.494 / 0.981 / 0.487 | 0.494 / 0.981 / 0.487 |
| 072814_R3P (44) | 0.419 / 0.815 / 0.396 | 0.494 / 0.866 / 0.372 | 0.494 / 0.866 / 0.372 |
| 032514_R4 (84) | 0.400 / 0.561 / 0.161 | 0.494 / 0.620 / 0.127 | 0.494 / 0.653 / 0.159 |
| 051514_R3 (80) | 0.509 / 0.740 / 0.231 | 0.494 / 0.642 / 0.148 | 0.494 / 0.662 / 0.169 |

Effect error 8.54 points against 7.22; with a noise floor near 7 this is a tie. The two early litters are
identical to the reference; the two treated from about 80 cells convert slightly fewer cells.

## Forecasts

D1 all complete (0.70) true; D2 64-cell labels equal reference (0.85) true; D3 fraction kept (0.75) true;
D4 128 cells, none undecided (0.80) true; D5 lineages keep label (0.75) true, 320/320; D6 one cavity (0.65)
true; D7 at least 100 pL (0.70) true; D8 at least 28 inner cells (0.70) true; D9 effect error below 13.78
(0.60) true; D10 at most 10.22 (0.40) true, 8.54; D11 partial response from about 80 cells (0.65) true.

## Frozen predictions, not scored

Effect in the late R4 window (from 104 cells) 0.088; late R6 (from 128 cells) 0.044. Late litters stay closed.

## Limits

One extra round; division order and directions come from the history, not from cell state or position;
a new daughter draws its own assigned commitment-time deviate; inner/outer status is not step-converged;
two-clock timing; fractions over all cells; five histories. Perfect inheritance (320/320) is what a model
without noise and with a strong memory must give, so it is a check of the machinery, not a biological finding.
