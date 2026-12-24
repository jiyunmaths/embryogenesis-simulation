# Assessment: erk-spread-v1

Claude, 19 December 2026, about 08:30. Registered 18 December 2026, 09:39:40 EST (protocol
`docs/erk_spread_protocol.md`). Fifteen runs, two workers. The workers were killed from outside at about 16:06 on
18 December and resumed at 16:16 without changing the protocol (`docs/erk_spread_resume_note.md`). The last run
finished at 00:48 on 19 December. The 41 pinned files were unchanged when I checked them at about 08:20 on
19 December. The pinned verifier agrees with the runner's `summary.json`
(`reviews/2026-12-19-claude-erk-spread-posthoc/verify-output.txt`).

**Registered result: one item scoreable (S1), false. Brier 0.64 on that item. S2–S13 are not scoreable.**

## What the registered scoring says

- **S1 (all 15 runs clean): false.** 14 of 15 are clean. `spread_control-1501` failed at t = 12.5 on the
  pocket-body division fit ("Constrained power-cell fit after a division with bodies failed"). This is the known
  fault that has now cost a run in four earlier studies. The run stays a failed run, as registered.
- **The two heterozygote arms are not scoreable.** The registration compares each arm with its own history's spread
  control, and the verifier refuses to score an arm when a run or its control is missing or unclean. S2–S13 are
  therefore held, not false.
- **The reading rule is not met.** It needs S2–S5 true, and none can be scored. The spread is **not adopted** and
  the freeze stands.

## Post hoc description (not scored)

Everything below is labelled post hoc. It is read from the 14 clean runs by
`reviews/2026-12-19-claude-erk-spread-posthoc/posthoc.py` (output beside it). It does not change the registered
result and is not a rescue: the items were not scored and I do not count them.

**Half Fgf4 (half secretion) against its own spread control, histories 1502–1505** (1501 has no spread control):

| History | Spread control PrE | Half Fgf4 PrE | GATA6-high cells | Kept | EPI rise |
| --- | --- | --- | --- | --- | --- |
| 1502 | 0.500 | 0.105 | 4 | 0.21 | +0.44 |
| 1503 | 0.650 | 0.200 | 8 | 0.31 | +0.40 |
| 1504 | 0.556 | 0.000 | 0 | 0.00 | +0.58 |
| 1505 | 0.522 | 0.100 | 4 | 0.19 | +0.34 |

- The knockout phenotype is partly relaxed: 3 of 4 histories keep 4–8 GATA6-high cells, where `half-dose-v1`
  kept 0 in 5 of 5. In 1501 the half-Fgf4 run has 5 GATA6-high cells (0.28 of the frozen control's share).
- It is not the embryo band. The ratio of summed shares is 0.18, below the registered 0.25–0.85 range and below
  the 0.4–0.6 read from Kang 2013. Had S2 and S3 been scored on these four histories, both would be false (only
  1503 reaches 0.25). S4 would be true.
- The grid prediction was 0.49–0.67. The 3D result is far below it.
- Half Fgf4 is still decided early: at 32–63 cells 90–100% of the inner-mass class is NANOG-high, with 0–5%
  undecided (control 91–99% undecided).

**Half Gata6 against its spread control:** kept 0.67, 0.65, 0.45 and 0.70 (ratio of summed shares 0.62), with
the EPI share higher in all four. `half-dose-v1` kept 0.25–0.53, so the spread raises the share kept. In 1501 there
is no spread control; its half-Gata6 PrE share is 0.575 against 0.55 in the frozen control, i.e. no reduction.

**The cost to the wild type (spread control, histories 1502–1505, against the frozen control):**

| Quantity | Spread control | Frozen control | Embryo |
| --- | --- | --- | --- |
| PrE share at t = 27 | +0.05, +0.10, +0.13, +0.10 higher | — | — |
| 64–89 cells, NANOG / GATA6 / undecided (mean %) | 42 / 53 / 5 | 26 / 29 / 45 | 17 / 35 / 48 |
| Settling time (units) | 0.0 in all four | 2.1, 1.3, 7.5, 9.3 | — |
| Agreement with the 32-cell lineage (shuffled 95th percentile) | 0.95–1.00 (0.77–0.80) | 0.68–0.86 (0.75–0.79) | regulative |
| Strictly inside at 128 cells | 31.0, 25.4, 26.8, 20.1 | 27.6, 24.9, 21.0, 26.2 | 23–46 |

- **Fates are decided earlier, not later.** At 64–89 cells only 5% are undecided (embryo 48%), so the stage table
  the frozen configuration matched is worse (S8 would be false).
- **Corrected 19 December, about 09:00** (`reviews/2026-12-19-claude-erk-spread-review.md`). The settling time of
  zero is a metric artefact, not a finding: the verifier's measure assumes a rising GATA6-high share, and in the
  spread runs the share falls to its final value, so both crossings land on the first row. The composition in fact
  stabilises at t 21.1–23.6, against 22.1–25.7 in the frozen controls — about 1–2 units earlier, not instantly.
  S9 would still be false. What is real is the loss of the progenitor stage: at 48 cells every frozen-control ICM
  cell is coexpressing (N/N_u 0.99–1.34, G/G_u 0.61–1.04) while every spread-control cell is already at an extreme
  attractor (N/N_u 0.000 with G/G_u 32–41, or N/N_u 2.2 with G/G_u 0.16–0.26). The saved `ng` rows are divided by
  the uniform state (4.2252, 0.2241), so the coexpressing state is (1, 1); the model's own `progenitors()` test
  calls every frozen cell above a progenitor and no spread cell.
- **Lineage-following is not relieved.** Agreement with the 32-cell ancestor is above the shuffled level in 4 of 4
  and higher than in the frozen control.
- **Shape is unchanged.** All 14 clean runs have a cavity of 453–486 pL and an inner mass opposite it (cosine
  −0.94 to −1.00), so S12 would be true. Strictly inside at 128 cells is within 4 cells of the frozen control in 2
  of 4 histories (S11 would be false).
- **Fate prediction (S10), computed 19 December** with the verifier's own definition on the four clean histories:
  pooled AUC **0.652** (0.73, 0.77, 0.41, 0.73 for 1502–1505; 90 PrE and 65 EPI cells). The embryo is 0.57–0.76
  (Simon 2020) and the grid circuit gave 0.88–0.95, so this is the first embryo-like signal-to-fate looseness the
  model has shown. S10 ("AUC ≤ 0.80", forecast 0.30) would be true. It stays unscored: the fifth control failed.
- **The spread was realised as registered.** The SD of the per-cell read multiplier is 0.139–0.206 across the four
  clean controls at t = 10, 14, 18, 22 and 26, and no cell reached the 0.05 floor (0 of 24,056 readings per run).
  The runs carry the measured 17% spread, so the failure is the mechanism's, not a bug.

## What this says

1. **A measured spread at formation is not enough.** It moves half Fgf4 from 0 to about 0.2 kept, a partial relaxation, but
   not to the embryo band, and it makes the wild-type timing worse (early, clonal, almost no undecided cells).
   Sharpened on 19 December: the spread buys embryo-like signal-to-fate looseness (AUC 0.652) and pays for it with
   the progenitor stage, which disappears entirely. Where the spread enters matters more than how large it is: a
   17% spread on the read gain of a switch this sharp (the 0.694 cliff, the 2.09 fold) is converted into an
   immediate decision at 36–48 cells.
2. **The keeping side is still unaddressed.** The spread acts on forming PrE. Keeping it is set by the commitment
   memory (commitment time 0.5), a fitted element, as in `reviews/2026-12-18-claude-dose-cliff`.
3. **The grid overstates the 3D result.** The grid said kept 0.49–0.67; 3D gave 0–0.31. The same pattern appeared
   for half Gata6 (grid 0.75, 3D 0.25–0.53 without spread). The grid has no maturation clock, staggered division or
   mechanics, so the cheap prediction cannot yet stand in for the 3D run.
4. **Under the freeze:** not adopted (rescue not met even post hoc, and the stage table is worse). It also adds a
   per-cell noise term, which conflicts with the 26 November strategy; that was the user's explicit choice to test.

## Numerics and limits

- 14 of 15 runs clean; the failed control is the registered consequence of the division-fit fault.
- Water and ligand residuals were not re-derived here; the verifier's "clean" status is relied on.
- The interrupted runs (`spread_control-1505`, `spread_fgf4_half-1504`) were rerun from the start, as recorded in
  the resume note. Their interrupted files are kept in `interrupted-2026-12-18/`.
- Four to five histories per arm; one cell moves the PrE share by about 0.025.
- Study discipline: it ran once; the failed run is not replaced.
