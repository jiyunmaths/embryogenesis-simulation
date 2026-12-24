# Audit of Codex's late MEK-inhibition contest (`late-meki-contest-v1`)

17 December 2026, about 09:45. Requested by the user ("Yes, audit it"). Files audited: `docs/late_meki_contest_protocol.md`,
`benchmarks/stage_response/late_meki_contest{,_baseline,_core,_full}.py`, `output/late-meki-contest-v1/`. My code and
recount are in `reviews/2026-12-17-claude-late-meki-contest-audit/`. This audit read the held-out late Saiz litters,
which the contest had already opened at 07:53.

## Summary

- **The numbers are right.** Every figure in `score.json` reproduces: the observed fractions from my own recount of
  the source table, the two cheap forecasts from a rerun (byte-identical files), and the full-model forecast from its
  run records. The lock chain is intact and the outcomes were scored three seconds after the lock.
- **The contest does not separate the models.** A forecast of "no effect at all" scores 7.9 points of effect error.
  The full model scores 6.2 and the reduced circuit 3.1. A perfect model would average about 7.1, because the two
  latest litters disagree in sign. Only the exposure-duration baseline (16.2) is clearly worse, and only because it
  extrapolates to a negative effect at 15 hours.
- **The full model predicts essentially no late response.** In history 1501 the treated and control runs differ by
  two NANOG-high cells in the earlier regime and by none in the later one. The small predicted effects (+0.021,
  +0.012) partly come from a change in how many cells count as strictly inside (34, 37, 33).
- **The reason is visible in the saved state.** At the treatment start every GATA6-high cell already carries a
  commitment memory of 0.66 or more, which keeps it GATA6-high without signal. Only two undecided cells remain at the
  earlier start and none at the later one.
- **The embryo still responds at 90–120 cells.** Primitive endoderm falls by 13 points in all three litters and
  double-positive cells appear. The model misses this. It is the same defect as the mid-stage mismatch: fates are
  fixed too early.

## 1. What was checked and how

| Check | Result |
|---|---|
| Lock order | Registration 16 Dec 23:52:08; lock 17 Dec 07:53:53.85; authorisation record 07:53:53.98; score 07:53:56. |
| Hash chain | Frozen forecast files equal the working files and the hashes inside the lock; lock hash equals its seal, the authorisation record and the hash in `score.json`; each forecast's recorded code hash equals the current script. |
| Forecasters' inputs | By reading the code: the three forecasters read the split metadata and the four calibration litters only. |
| Observed fractions | Recounted from `FGF_all_pooled_trans.csv` with my own code: identical to `score.json` for all five litters, both regimes, and the duplicate-row sensitivity. |
| Duration baseline | Own least-squares fit: intercept −1.0757, slope 0.05958 per hour; rerun file byte-identical. |
| Reduced circuit | Rerun file byte-identical (control 43/110, treated 57/110 and 53/110). |
| Full model | Forecast equals the run records: control 14 of 34, treated 16 of 37 (earlier regime) and 14 of 33 (later). Runs clean (ligand ≤ 4e-12, ledger ≤ 0.004 pL, cavity 412–459 pL). Not rerun (8 hours). |
| Error arithmetic | Effect and arm errors recomputed: identical. |

Two things could not be verified from files.
- That no outcome was read before the lock. The source table holds calibration and held-out rows together, so this
  rests on the code, which I read, and on the record of earlier sessions.
- The full-model endpoint readings themselves. Only endpoint counts and the checkpoints at the treatment starts
  were saved, not the trajectories.

One oddity: the baseline and circuit forecasts were written into `frozen/` at 23:53 and 23:55, eight hours before the
joint lock, although the current freeze step refuses to run while a forecast is missing. Their contents equal the
lock's, so nothing changed, but they were placed there by a step that is not in the contest script.

## 2. The result

Observed, equal-litter means of EPI share of the inner cell mass:

| Regime | Litters | Control | Treated | Effect | Standard error of effect |
|---|---|---|---|---|---|
| 90–120 cells, 20 h | 3 | 0.368 | 0.434 | +0.066 | 0.030 |
| over 120 cells, 15 h | 2 | 0.278 | 0.369 | +0.091 | 0.149 |

The later regime's two litters give +0.240 and −0.057. One control embryo there has 1 EPI cell among 47 inner cells
(26 are double-negative) and drives the first figure.

Forecast errors (forecast minus observed):

| Forecast | Effect error, 90–120 | Effect error, over 120 | Effect error, mean absolute | Arm error, mean absolute |
|---|---|---|---|---|
| Exposure-duration baseline | +0.050 | −0.273 | 0.162 | 0.099 |
| Reduced circuit (5 histories) | +0.061 | −0.001 | 0.031 | 0.083 |
| Full model (history 1501) | −0.045 | −0.079 | 0.062 | 0.059 |
| No effect, calibration control mean (mine, post hoc) | −0.066 | −0.091 | 0.079 | 0.056 |
| Expected for a perfect model (mine) | | | about 0.071 | |

## 3. Reading

**What the contest's own rules say.** The full model beats the baseline by 10.0 points (clears the 5-point margin)
and trails the reduced circuit by 3.1 points (does not clear it). In the primary regime it is inside the 10-point
margin; in the secondary regime it is outside because its control arm is 13 points high.

**Why this is weak evidence.**
- In the primary regime alone the four forecasts are within 2 points of each other in absolute error (0.045–0.066),
  with a standard error of 0.030.
- The baseline's defeat comes from the later regime only, where a straight line through four early litters gives a
  negative effect.
- The reduced circuit ranks first while failing its own calibration (largest early-litter error 0.222; 11.4 points
  mean effect error on the four calibration litters).
- The full model used one history; the circuit used five, and its five range from 0 to 5 switched cells of 22. In
  history 1501 the circuit also predicts almost nothing (+1 cell and 0 cells).
- The full model's reading is strictly inside cells, not the ICM-class reading that has been standard since
  15 December. All strictly inside cells are ICM-class, and 3–7 ICM-class cells are left out; their labels were not
  saved, so the standard reading cannot be recomputed.

**What the model actually predicts (post hoc, from the checkpoints).** State of ICM-class cells at the treatment start:

| History | Start | NANOG / GATA6 / undecided | Lowest memory among GATA6-high cells | GATA6-high cells with memory under 0.5 |
|---|---|---|---|---|
| 1501 | 104 cells | 13 / 19 / 2 | 0.66 | 0 |
| 1501 | 128 cells | 17 / 21 / 0 | 0.99 | 0 |
| 1502 | 104 cells | 14 / 15 / 0 | 0.32 | 1 |
| 1502 | 128 cells | 21 / 18 / 0 | 0.89 | 0 |
| 1503 | 104 cells | 14 / 15 / 3 | 0.69 | 0 |
| 1503 | 128 cells | 18 / 21 / 0 | 0.89 | 0 |
| 1504 | 104 cells | 18 / 12 / 2 | 0.24 | 2 |
| 1504 | 128 cells | 22 / 16 / 0 | 0.59 | 0 |
| 1505 | 104 cells | 14 / 10 / 5 | 0.11 | 1 |
| 1505 | 128 cells | 20 / 13 / 4 | 0.79 | 0 |

The memory adds up to three units of signal-independent drive, so a GATA6-high cell with memory near 1 cannot be
reverted by blocking the signal. The late response is therefore the number of cells that are still undecided or
weakly committed when the block starts: 2, 1, 3, 4 and 6 cells at 104 cells, and 0, 0, 0, 0 and 4 at 128 cells.
History 1501 is among the least responsive.

**Forecast for the replication, stated before its endpoint runs finish** (they were at t ≈ 25 of 34 in the control
arm at 09:40). From the table: five-history mean EPI effect between +0.03 and +0.09 at 104 cells and between 0 and
+0.03 at 128 cells, with history 1505 the largest. If so, the replication will look closer to the embryo at 90–120
cells than history 1501 did. It is no longer a blind test: the outcomes are open and the protocol says so.

**What the embryo shows that the model does not (post hoc, mine).** At 90–120 cells:

| Share of inner cell mass | Control | Treated | Effect | Litters |
|---|---|---|---|---|
| Primitive endoderm, embryo | 0.593 | 0.460 | −0.133 (SE 0.037) | −0.10, −0.21, −0.09 |
| Primitive endoderm, full model | 0.588 | 0.568 | −0.021 | one history |
| Primitive endoderm, reduced circuit | 0.609 | 0.482 | −0.127 | five histories |
| Double-positive and double-negative, embryo | 0.040 | 0.106 | +0.066 | |
| Undecided, full model | 0 | 0 | 0 | |

The control composition matches well (0.588 against 0.593). The response does not: in the embryo, inhibition at this
stage removes primitive endoderm cells and produces double-positive cells, while the model's GATA6-high cells stay
put. Above 120 cells the embryo's primitive endoderm no longer responds (−0.013), which the model matches.

## 4. Consequences

- The held-out late litters are now spent as a blind test. `docs/parameter_ledger.md`, section 7, item 1 should be
  read as done.
- Scored by the contest's rule, the frozen configuration neither passes nor fails: it sits at the level of a
  no-effect forecast, inside the noise.
- The informative finding is mechanistic and post hoc: commitment in the model is complete and signal-independent by
  about 100 cells, while the embryo's primitive endoderm is still signal-dependent at 90–120 cells. This agrees with
  the mid-stage mismatch found in the step-convergence study (NANOG decided too early at 64–89 cells).
- Under the freeze rule this is not a licence to retune the commitment time against these litters. A change would
  need an independent measurement or two results it was not chosen against.

## 5. Limits of this audit

- The full-model runs were not rerun.
- The bootstrap intervals were checked by inspection only (with three litters they are the range of litter errors).
- The primitive endoderm reading and the no-effect comparison were chosen after seeing the outcomes.
- I did not audit the replication's scoring script; it has not produced a result yet.
