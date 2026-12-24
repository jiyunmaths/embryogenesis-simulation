# Assessment: coupled-lead-step-convergence-v1

Registered 16 December 2026, 17:45 EST. Runs 18:10 to 01:13 on 17 December. Protocol:
`docs/coupled_lead_step_convergence_protocol.md`. All five new runs finished clean (water ledger
residual ≤ 0.007 pL, ligand error ≤ 4e-12, no rejected steps). The pinned verifier agrees with the
runner's `summary.json` (`verifier-output.txt` in the study folder).

**Result: 14 of 17 items true, Brier 0.138.**

## Reading rules (set before the runs)

- **Shape converged at the half step** (S2 and S4 true): **yes.** Quarter against half, the strict
  inside count at 128 cells differs by 2.2 and 1.1 cells and the inside count by 0.2 and 1.5.
- **Timing converged at the half step** (S17 true): **yes.** No entry of the 64–89 or 90–119 cell
  table moves by more than 6.9 points between half and quarter step.

## Items

| Item | Statement | Forecast | Outcome | Value |
|---|---|---|---|---|
| S1 | all five new runs clean | 0.70 | true | 5 of 5 |
| S2 | quarter vs half, strict gap at 128 ≤ 8 | 0.72 | true | 2.2, 1.1 |
| S3 | the same gap ≤ 4 | 0.45 | true | 2.2, 1.1 |
| S4 | quarter vs half, inside gap ≤ 8 | 0.72 | true | 0.2, 1.5 |
| S5 | quarter vs half, NANOG-share gap ≤ 0.05 | 0.85 | true | 0.008, 0.016 |
| S6 | half vs coarse (1503–1505), strict gap at 128 ≤ 8 | 0.55 | true | 1.4, 0.6, 0.1 |
| S7 | half step, strict at 128 ≥ 20 in all three | 0.85 | true | 24.9, 21.0, 26.2 |
| S8 | half step, inside at 128 within 23–46 | 0.88 | true | 39.4, 30.4, 37.0 |
| S9 | half vs coarse, NANOG-share gap ≤ 0.05 | 0.85 | true | 0.031, 0.039, 0.039 |
| S10 | half vs coarse, strict gap at 64 cells ≤ 3 | 0.60 | **false** | 4.1, 0.5, 2.1 |
| S11 | half step, five-history 64–89 table within 10 points of 17 / 35 / 48 | 0.40 | **false** | 28.5 / 30.4 / 41.1 (NANOG 11.5 high) |
| S12 | half step, five-history 90–119 table within 10 points of 38 / 50 / 12 | 0.75 | true | 47.7 / 45.0 / 7.3 (largest gap 9.8) |
| S13 | layering at half step in all three | 0.85 | **false** | 1504: 16 of 23 decided lining cells GATA6-high (0.696 against 0.70) |
| S14 | cavity 335–525 pL in all five | 0.93 | true | 476–486 |
| S15 | mass opposite the cavity, cosine ≤ −0.9 | 0.92 | true | −0.99 to −1.0 |
| S16 | ICM-class NANOG share 0.35–0.65 | 0.82 | true | 0.45–0.58 |
| S17 | quarter vs half, stage tables move ≤ 10 points | 0.60 | true | 6.9, 6.0 |

## What it means

1. **The half step is the converged step for the shape numbers.** The quarter step agrees with it
   in both histories where it was run.
2. **The coarse step is unreliable in some histories.** In 1501 and 1502 the coarse step gave 18–20
   strictly inside cells; the half and quarter steps give 26–28. In 1503–1505 coarse and half agree
   within 1.4 cells. The confirmation study's failed item K24 was the coarse step's error.
3. **At the half step the inner mass is larger and more regular:** strictly inside at 128 cells
   27.9, 27.6, 24.9, 21.0, 26.2; deep NANOG cells 18, 20, 18, 8, 21.
4. **The 64-cell count is still short.** Strictly inside at 64 cells is 14.0–17.9 at the half step
   (embryo about 22).
5. **Fate timing at the half step is early at 64–89 cells.** NANOG-high cells are 28.5% of the
   inner class against the embryo's 17%; the undecided share is 41% against 48%. The 90–119 stage is
   inside 10 points, by 0.2.
6. **Layering is not perfect in every history.** In 1504 seven NANOG-high cells line the cavity.

## Post hoc notes (not scored)

- The confirmation study's outcomes stand as registered. At the half step its item K15 (strict ≥ 20
  at 128 cells in at least four histories) would hold in five of five; K13 (≥ 18 at 64 cells) would
  still fail.
- Half-step and quarter-step runs are not exactly repeatable; the repeat noise of 2–3 cells from the
  confirmation study applies to every number here.

## Limits

- The quarter step was run in two histories only.
- Convergence in the time step says nothing about the settings chosen against embryo results
  (`docs/parameter_ledger.md`).
- One run per history and step.
