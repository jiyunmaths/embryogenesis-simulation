# Review of my own tests finished on 17 December

Written 17 December 2026, 23:30, by Claude, at the user's request. Two things of mine finished today:

1. `coupled-lead-step-convergence-v1`, complete at 01:13 and assessed at 01:14.
2. Six of the ten runs of `half-dose-v1` (histories 1501, 1502, 1503, both arms). The other four are running and
   should finish about 04:00 on 18 December.

**The half-dose part is an interim reading, not the registered score.** I opened the six finished runs for this
review. The runner, thresholds, forecasts and verifier are pinned (37 files, checked unchanged at 23:08), so the
reading cannot affect the remaining runs or the score. The registered result is the one the pinned verifier gives
on all ten runs. The script and its output are in the folder of the same name.

**Update, 18 December 04:50.** All ten runs finished. Final registered result: 12 of 17 items true, Brier 0.164;
the Fgf4 arm fails and the Gata6 arm passes (4 of 5 histories keep at least a quarter of the share). See
`docs/half_dose_assessment.md`. The text below is the interim reading as written.

## Summary

- **Step convergence: holds.** The pinned verifier, rerun tonight, agrees with the stored result (14 of 17, Brier
  0.138). The half step is converged for shape. Fate timing at 64–89 cells is the weakest point.
- **Half Fgf4: the model behaves like the full knockout.** In all three histories every inner-mass cell becomes
  NANOG-high and no GATA6-high cell forms, from the 32-cell stage. The embryo keeps roughly half of its primitive
  endoderm. This arm has already failed its registered pass rule.
- **Half Gata6: right direction and right character, at the strong edge.** GATA6-high cells fall to about a quarter
  of the control share, NANOG-high cells rise, undecided cells persist, and primitive endoderm forms 6–7 time units
  later. Whether the arm passes depends on the two histories still running.
- **The fate change alters shape.** With no GATA6-high cells, fewer cells stay inside (15–23 strictly inside
  against 25–28). Two shape items have already failed.

## 1. Step convergence (`coupled-lead-step-convergence-v1`)

| Check | Result |
|---|---|
| Pinned verifier rerun 17 Dec 23:20 | agrees with `summary.json`: 14 of 17 true, Brier 0.138 |
| Quarter against half step, strictly inside at 128 cells | gaps 2.2 and 1.1 cells (repeat noise is 2–3) |
| Half against coarse step, three further histories | gaps 1.4, 0.6, 0.1 cells |
| Stage tables, quarter against half | largest move 6.9 and 6.0 points (limit 10) |

What I would add to the assessment written at 01:14:

- **The quarter step was run in two histories only**, and each step once. "Converged" means "within repeat noise in
  two histories".
- **Fate timing is the least converged reading.** In 1501 the NANOG half time is 15.7 at the half step and 17.9 at
  the quarter step, and the NANOG-high share at 64–89 cells falls from 37% to 30% (embryo 17%). The finer step moves
  toward the embryo, so part of the "fates too early" failure (item S11) may be step error.
- **The three failures stand:** 64-cell inside count in 1503 (gap 4.1), the 64–89 stage table (NANOG 11.5 points
  high), and layering in 1504 (0.696 against 0.70).

## 2. Half-dose study, interim (3 of 5 histories)

All six runs are clean: reached t = 27, no rejected steps, water residual at most 0.004 pL, ligand error at most
7e-12, dose applied at every network step.

### Inner-mass class at the end (NANOG-high / GATA6-high / undecided)

| History | Control | Half Fgf4 | Half Gata6 |
|---|---|---|---|
| 1501 | 18 / 22 / 0 | 36 / 0 / 0 | 23 / 5 / 6 |
| 1502 | 22 / 18 / 0 | 38 / 0 / 0 | 28 / 4 / 4 |
| 1503 | 18 / 22 / 0 | 41 / 0 / 0 | 30 / 7 / 5 |
| GATA6-high share | 0.55, 0.45, 0.55 | 0, 0, 0 | 0.147, 0.111, 0.167 |
| Share kept (pass needs ≥ 0.25) | | 0, 0, 0 | 0.27, 0.25 (0.247), 0.30 |

The two finer-step control runs differ from the controls by 0.000 in GATA6-high share and by 0.000 and 0.050 in
NANOG-high share, so every effect above is far outside run-to-run noise.

### Timing

| Reading | Control | Half Fgf4 | Half Gata6 |
|---|---|---|---|
| Undecided at 32–63 cells | 91–99% | 0% | 8–12% |
| Undecided at 90–119 cells | 0–9% | 0% | 62–69% |
| GATA6-high half time | 17.1–17.8 | never | 23.2–25.0 |
| NANOG-high half time | 15.7–18.3 | 9.1 | 9.6 |

### Shape

| Reading at 128 cells | Control | Half Fgf4 | Half Gata6 |
|---|---|---|---|
| Strictly inside | 27.9, 27.6, 24.9 | 23.2, 15.0, 17.8 | 27.9, 21.2, 25.3 |
| Inside | 38.5, 37.9, 39.4 | 31.0, 20.0, 26.9 | 33.2, 29.3, 35.3 |
| Cavity (pL) | 465–482 | 486 | 460–486 |
| Inner-mass class size | 40, 40, 40 | 36, 38, 41 | 34, 36, 42 |

### Items already decided, whatever the last four runs give

| Item | Statement | Forecast | Status |
|---|---|---|---|
| F2 | half Fgf4 keeps ≥ 25% of the control's GATA6-high share in at least 4 histories | 0.22 | **false** (0 in three) |
| F6 | half Fgf4 keeps ≥ 80% undecided at 32–63 cells in at least 4 histories | 0.12 | **false** (0% in three) |
| C2 | every new run has 23–46 cells inside at 128 cells | 0.70 | **false** (20.0 in half Fgf4, 1502) |
| C4 | strictly inside within 4 cells of control in at least 4 histories, both arms | 0.45 | **false** (half Fgf4 gaps 4.8, 12.6, 7.1) |

By the registered reading rule an arm passes only if its direction items and its "kept" item are true. **The Fgf4
arm fails.** The Gata6 arm is open: its "kept" item (G2) needs four of five histories, 1502 misses narrowly (4 GATA6-high
cells of 36, where 4.05 would be needed), so both remaining histories must pass.

### Reading

- **Half Fgf4 equals no Fgf4 in the model, and the cause is not a shortage of signal.** The signal recorded in
  these runs is 4.1–4.6, about the same as in controls at the same stage (about 4), because twice as many cells secrete at half
  the rate. The one-cell calculation I made before registration gives the reason: with secretion halved the only
  uniform state is already NANOG-high, and it is stable. Mixed states with GATA6-high cells exist in that
  calculation (NANOG-high fraction 0.40 to 1.00), but nothing moves a cell out of the uniform state toward them.
  The three-dimensional model adds nothing to that prediction.
- **The early co-expression period is lost.** Kang 2013 reports GATA6 and NANOG together in every inner cell up to
  32 cells in every genotype, including the knockout. In the model GATA6 production is proportional to the signal,
  and the cells start in a state that is already NANOG-high with low GATA6. My reading is that the model lacks an
  early, signal-independent GATA6 expression that would give every cell a route to either fate; this is an
  interpretation, not a tested result.
- **Half Gata6 resembles Schrode 2014 in kind.** Fewer GATA6-high cells, more NANOG-high cells, delayed primitive
  endoderm and persisting undecided cells are all reported for the heterozygote. The size of the loss (about three
  quarters) is probably too large, but I recorded no number from the paper to test that against.
- **The early NANOG label in the Gata6 arm is partly a labelling effect.** The NANOG-high share is about 90% at
  32–63 cells, 13% at 64–89 and 57–69% at the end. With halved production the uniform state sits on the label
  threshold (7.31 against 7.30), as the protocol noted. The 9.6 half time should not be read as early epiblast.
- **Fate feeds back on shape.** The inside counts fall when GATA6-high cells are missing. Kang reports an inner
  cell mass of normal proportion in the mutants. The class size agrees (36–41 against 40); the geometric inside
  count does not.
- **Baselines.** "No effect" is wrong for both arms. "Full loss" is exactly right for the Fgf4 arm and wrong for
  the Gata6 arm. The one-cell shared-pool map is right in kind for both.

## 3. Still owed

- Final score from the pinned verifier on all ten runs, and `docs/half_dose_assessment.md` with per-history
  margins. Expected after about 04:00 on 18 December.
- The Fgf4 failure is a failure of the frozen configuration. Under the freeze rule it is reported, not tuned.
