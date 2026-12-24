# Assessment: coupled-lead-confirmation-v1

Written 16 December 2026 by Claude, after the study finished at 14:09. Protocol:
`docs/coupled_lead_confirmation_protocol.md`. Registered 15 December 20:31:33, before any run on histories 1501–1505.

## Outcome

- 23 of 23 runs clean. 24 of 24 items scored. **20 true, 4 false.** Brier score 0.142 (always saying 0.5 gives 0.25).
- The pinned verifier (`reviews/2026-12-15-claude-coupled-lead-confirmation-verify.py`), which imports nothing from
  the study, recomputed every reading from the run files and agrees with `summary.json`. Its output is saved as
  `verifier-output.txt` in the study's output folder.
- No run was repeated, rescued or excluded. No pinned file was edited.

**In one sentence.** The configuration's identity timing, its late response to a signal block, its one-sided inner
mass and its layering carried over to five histories it had never seen, but its inner-mass size is not converged
in the time step, its fates follow cell lineage more than chance, and the inside count at 64 cells is still short.

## The four false items

| item | claim | forecast | result |
|---|---|---|---|
| K7 | fates do not follow the 32-cell ancestor (≥4/5) | 0.55 | 1 of 5. Agreement 0.75, 0.86, 0.90, 0.85, 0.82 against shuffled 0.75, 0.78, 0.77, 0.75, 0.76 |
| K13 | ≥18 strictly inside cells at 64 cells (≥4/5) | 0.04 | 0 of 5: 16.0, 17.0, 13.8, 13.5, 17.5 (embryo about 22) |
| K15 | ≥20 strictly inside cells at 128 cells (≥4/5) | 0.65 | 3 of 5: 18.1, 19.7, 26.2, 21.6, 26.3 |
| K24 | half the time step moves the strict inside count by at most 8 | 0.80 | gaps 9.8 and 7.9 cells; the first is over |

Read with the interpretation fixed in advance:

- **K24 false: the configuration is not converged in the time step for shape.** At half the step the two histories
  have 27.9 and 27.6 strictly inside cells against 18.1 and 19.7, and 18 and 21 deep cells against 2 and 8. The
  protocol says that no claim from the lead is settled until this is resolved. That applies to every shape number
  below, including the ones that passed.
- **K7 false: fates are partly clonal.** The protocol's reading is that independence from lineage depended on the
  unequal-inheritance draws of the tuning histories, and that the draw needs a mechanistic replacement before more
  tuning. On the tuning histories agreement sat at the shuffled level; on four of five new ones it is 0.05–0.13 above.
- **K13 false as expected.** Retention between 32 and 64 cells is still the open shape problem.
- **K15 false** is within noise of its threshold (the identical repeat run differs by 2.5 and 1.9 cells) and is
  dominated by the K24 problem: at half the step both histories would pass.

## What held

Identity (control arm, ICM-class cells, mean of five histories; embryo in brackets):

| stage | NANOG / GATA6 / undecided % |
|---|---|
| 32–63 cells | 3 / 2 / 95 (15 / 1 / 84) |
| 64–89 | 23 / 30 / 47 (17 / 35 / 48) |
| 90–119 | 41 / 44 / 15 (38 / 50 / 12) |
| 120 and above | 49 / 47 / 4 (48 / 47 / 5) |

- K2, K4, K5 true. **K3 true against a forecast of 0.15**: the 64–89 mean is within 6 points on every share. On the
  tuning histories NANOG-high cells appeared a stage early; on the new ones they do not.
- K6 true: end NANOG-high share of ICM-class cells 0.55, 0.53, 0.40, 0.50, 0.50.

Signalling (share of all cells, as registered):

| litter | block from | model effect | embryo | per history |
|---|---|---|---|---|
| `032514_R4` | t = 19.0 | +0.20 | +0.16 | 0.13, 0.23, 0.23, 0.15, 0.27 |
| `051514_R3` | t = 18.25 | +0.29 | +0.23 | 0.27, 0.31, 0.28, 0.25, 0.36 |
| `041114_R5` | t = 10.0 | +0.55 | +0.69 | 0.56, 0.54 |
| `072814_R3P` | t = 12.125 | +0.55 | +0.40 | 0.56, 0.54 |

- K8 true (late effects within 0.04 and 0.06 of the embryo; the limit was 0.07). K9, K10, K12 true (near-forced).
- K11 true, narrowly: four-litter error 9.9 points against a limit of 10. The frozen reference scores 7.2 and the
  exposure-hours baseline 13.8. Both early blocks convert every cell, as known in advance, so 7.3 is the floor.

Shape:

- K14 true: 25–40 inside cells at 128 cells. K16 true: inner mass opposite the cavity in 4 of 5 (cosine −0.87 in
  1501, −0.98 to −1.00 in the others). K17 true: cavity 475–486 pL.
- K18 true in 4 of 5: deep cells 2, 8, 15, 5, 19, every one NANOG-high. K19 true in 4 of 5: decided lining cells
  GATA6-high 18/23, 15/19, 23/24, 16/26, 19/19.

Coupling:

- K20 true, narrowly: the block from t = 18.25 changes the strict inside count at 128 cells by −4.7, −3.1, −6.9,
  +3.4, −13.0 (mean −4.8; limit −4). K21 true: more NANOG-high lining cells under the block in 4 of 5.
- As fixed in advance: this is fates acting on shape through the fitted layering rule, and it looks wrong-signed
  against the open calibration litters, where the inner mass is larger under the block.

Numerics:

- K22 true: the repeat's NANOG share differs by 0.000 and 0.008. K23 true: the half step's by 0.000 and 0.016.

## Margins

Five true items sit close to their limits: K8 (0.063 against 0.07 for the earlier late block), K11 (9.88 against
10), K18 and K19 (4 of 5, one history each at the edge), K20 (−4.8 against −4, one history of opposite sign). None
of them would survive a modest shift. They are true as registered, and thin.

## Post hoc readings (not scored; made after outcomes)

1. **Block effect on ICM-class cells only** (the reading the user made standard on 15 December; the protocol said it
   would be reported, not scored): `032514_R4` +0.20 (0.10, 0.28, 0.20, 0.18, 0.24), `051514_R3` +0.28 (0.20, 0.28,
   0.35, 0.25, 0.34), both early litters +0.46. Four-litter error 9.5 points. The ICM-class reading tells the same
   story as the all-cell one here.
2. **The ICM-class cell number does not change under any block**: 40 (38 in 1505) in every control and block run. In
   the four open litters the inner-mass share rises under the block. The model has no route for this.
3. **An early block removes the inner mass's interior.** With the block from t = 10 or 12.125 every cell is
   NANOG-high, the strict inside count at 64 cells falls from 16–17 to 6.5–11.8, and no run has a deep cell at the
   end (control 2 and 8). This is the layering rule again: NANOG-high cells are given a costly cavity face, so an
   all-NANOG inner mass cannot line the cavity. It is opposite in sign to the embryo.
4. **The half step changes more than the registered items caught.** Besides the inside counts, the 64–89 stage
   table in 1502 moves from 25 / 28 / 47 to 34 / 38 / 28, the cavity is 465 and 470 pL against 486, and the lining is
   0 NANOG / 22 GATA6 and 0 / 17 against 5 / 18 and 4 / 15. The half-step runs look more like the embryo on shape and
   less like it on the 64–89 timing. K3's pass may therefore not survive refinement. Two histories only.
5. **Repeat noise in shape**: identical runs differ by 2.5 and 1.9 strictly inside cells and by 3.4 and 2.6 inside
   cells at 128 cells; fates differ by at most one cell.
6. The lens crossing flag is 1 in the 1504 and 1505 controls, in the four late-block runs of those two histories and
   in the half-step run of 1501. No step was rejected in any run.

## What this does and does not establish

- **Established (registered, unseen histories):** the exploratory configuration's three outcomes appear together
  beyond the histories it was tuned on. Condition B of the manuscript (outcomes together) is met at the registered
  step size, with K7, K13 and K15 as the recorded misses.
- **Not established:** that these numbers are properties of the equations and not of the step size (K24). A
  step-refinement check on more histories is needed before the shape numbers are quoted as results.
- **Unchanged:** it is not a unified model. Thirteen elements are hand-set or fitted, the NANOG / GATA6 decision
  runs in outer cells too, and the fate-to-shape link it shows is wrong-signed against the embryo. The inner-mass-only
  position gate work (`benchmarks/explore_gate.py`) addresses the second of these and is exploratory.

## Suggested next steps (not started)

1. Step refinement of the control on the remaining three new histories, and one further halving on two, registered
   as a convergence check. This decides whether the shape readings stand.
2. Replace the per-division random inheritance draw with a mechanistic source of variation (K7), which is also the
   open question about the equation-driven identity strategy.
3. Replace the fitted cavity-face rule (post hoc readings 2 and 3).
