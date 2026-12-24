# Coupled model against the Saiz 2016 calibration litters: assessment

Study `saiz-coupled-calibration-v1`, registered 7 December 2026 22:47 EST, run once, finished 8 December about
00:28 EST. [Protocol](saiz_coupled_calibration_protocol.md),
[runner](../benchmarks/saiz_coupled_calibration.py),
[independent verifier](../reviews/2026-12-07-claude-saiz-coupled-verify.py). Output:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz-coupled-calibration-v1/`.

## Result

**The coupled model fails the benchmark's calibration limit and does no better than guessing each litter's
effect from the other three.** With the inhibitor as a complete block, every cell becomes NANOG-high in every
litter, so the model predicts the same effect (0.525) whatever the starting stage. Embryos show a large effect
when treated at 32–64 cells and a small one at 64–90 cells. The later, closed litters were not opened.

Qualified: all 70 runs complete. 11 of 15 forecasts on the right side, Brier 0.111. The verifier, which rebuilds
the observed fractions from the cell table, matches the scorer.

## Numbers

Epiblast fraction after treatment; model values are means of five histories, all 64 cells.

| Litter | Start stage | Observed control / treated / effect | Complete block: predicted | Effect error |
|---|---|---|---|---|
| 041114_R5 | 32–64 cells | 0.286 / 0.974 / 0.688 | 0.475 / 1.000 / 0.525 | −0.163 |
| 072814_R3P | 32–64 cells | 0.419 / 0.815 / 0.396 | 0.475 / 1.000 / 0.525 | +0.129 |
| 032514_R4 | 64–90 cells | 0.400 / 0.561 / 0.161 | 0.475 / 1.000 / 0.525 | +0.364 |
| 051514_R3 | 64–90 cells | 0.509 / 0.740 / 0.231 | 0.475 / 1.000 / 0.525 | +0.294 |

Mean absolute effect error, in percentage points:

| Predictor | Error |
|---|---|
| Exposure hours, fitted to the other litters | 13.78 |
| Slow genes (×10), complete block | 22.97 |
| Mean effect of the other litters | 23.09 |
| Half-strength reading | 23.31 |
| Complete block (declared primary) | 23.75 |
| No effect | 36.90 |

No arm meets the 0.10 limit on every control, treated and effect error. The largest errors of the primary arm
are the treated fractions of the two later litters (+0.44 and +0.26): embryos keep a quarter to a half of their
inner cells out of the epiblast class; the model keeps none.

Control fractions are within 0.10 in three litters (mean absolute error 0.089) and 0.19 too high in the fourth.

## Other findings

- **Slow genes change nothing.** With the gene time constant ten times longer, all 64 cells still convert within
  the 12.5–18 unit exposures. Slower kinetics alone, at this factor, do not produce the stage dependence.
- **Half-strength reading is stage-dependent, in the embryo's direction** (post hoc observation). Predicted
  effects are 0.39 for the litter treated at t = 10, when 85% of model cells are still undecided, and 0.04–0.08
  for the three treated after fates have formed. The observed order is the same (0.69, 0.40, then 0.16, 0.23).
  Its overall error is no better (23.31) because it under-predicts every litter. The stage dependence comes from
  treating before versus after fate formation, not from commitment.
- **Fates form too early in the model.** Starting littermates are 80–90% unassigned at 32–64 cells and 20% and
  79% at 64–90 cells. The model is 85% undecided at 37.5 cells but only 7% at 46 cells and 0% from 64 cells.
  The model has no extended coexpressing stage.
- Inner cells only (not scored, status not converged): control 0.37–0.39, treated 1.0 under block; the reading
  of the result does not change.

## Forecasts

| | Statement | Given | Outcome |
|---|---|---|---|
| S1 | All 70 runs complete | 0.85 | true |
| S2 | Block: treated ≥ 0.95 in all litters | 0.90 | true |
| S3 | Block: effect error ≤ 0.10 | 0.03 | false |
| S4 | Block beats mean-of-others baseline | 0.45 | false (23.75 against 23.09) |
| S5 | Block beats no-effect baseline | 0.93 | true |
| S6 | Block beats exposure-hours baseline | 0.04 | false |
| S7 | Block: control error ≤ 0.10 in all litters | 0.05 | false |
| S8 | Block: mean control error ≤ 0.10 | 0.60 | true (0.089) |
| S9 | Block: no stage dependence | 0.85 | true (identical effects) |
| S10 | Half: mean effect ≤ 0.10 | 0.50 | **false** (0.136) |
| S11 | Slow block: treated < 0.95 somewhere | 0.50 | **false** |
| S12 | Slow block error below block | 0.40 | **true** (22.97 against 23.75, from the control only) |
| S13 | ≥ 50% undecided at start in both early litters | 0.60 | **false** (0.85 and 0.07) |
| S14 | ≤ 10% undecided at start in both later litters | 0.85 | true |

S15 (any arm meets the benchmark limit, 0.03) was false. S2, S3, S6, S9 were near-forced by the fate-response
study and by arithmetic on known data; they carry little information. The informative ones are S10, S11 and S13.

## What this does and does not show

It shows, against embryo measurements, the two gaps the model's own tests pointed to: nothing stabilises a fate
once formed, and fates form about one stage too early with no long coexpressing phase. It does not show which
mechanism is missing. The forecasts were retrospective (the calibration outcomes were known to me), the litters
are four, stage is confounded with exposure length, the model's 64 cells include no trophectoderm, and the
1.6 hours per time unit rests on an unverified 12-hour cycle. Choosing a reading factor between 0 and 0.5 to
lower the error would be a fit on four litters and has not been done.

The benchmark's later litters remain closed, as its rule requires after a failed calibration.
