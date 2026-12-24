# Does the exploratory coupled lead hold on histories it was never tuned on? (coupled-lead-confirmation-v1)

Drafted on 15 December 2026 after the exploratory search of 13–15 December and the user's go-ahead ("Yes, register
it"). It was registered before any run on the new histories, and the registration time is in `registration.json`.

- Runner: `benchmarks/coupled_lead_confirmation.py`.
- Tests: `tests/test_coupled_lead_confirmation_study.py`.
- Verifier: `reviews/2026-12-15-claude-coupled-lead-confirmation-verify.py`.

## Question

The search produced one configuration that, on the histories it was tuned on, matches mouse embryos on fate timing,
on the late MEK-block effect, on clonality, and on where the two ICM fates sit, with an inner mass on one side of the
cavity. Every piece of it was chosen after looking at results. This study asks whether it holds on five histories
that no run of any kind has used.

1. Identity: do ICM fates appear at the embryo's stages and in its proportions, without following cell lineage?
2. Signalling: does a signal block change the NANOG-high share by the embryo's amount, at the embryo's stages?
3. Shape: is there an inner mass of the embryo's size on one side of the cavity, NANOG-high cells deep and
   GATA6-high cells lining the cavity?
4. Coupling: does a signal block change the shape?
5. Numerics: are the readings stable under a repeat run and under half the time step?

## What was known before drafting

All of this is exploratory: unregistered screens, no forecasts, settings chosen after results. The record is in the
memory note `aggressive-search-mode.md` and the run files under `output/benchmarks/explore-retention/`.

**The configuration** (the screen's arm `k2/layer_combo`; class `ExploreCavity` in
`benchmarks/explore_retention.py`). It runs on the early-clock 128-cell chassis (pump on at 32 cells, t = 9.125, at
the full rate).

| part | setting | how it was arrived at |
|---|---|---|
| apolar outside tension | k = 1.5 from 32 cells | screened on 1313, 1314 |
| ICM-class polarity lock | on | screened |
| soft seal of the outer layer | 100 | screened |
| guarded descent steps per time step | 4 | screened |
| polarity inheritance beta | 0.8 | screened |
| cohesion | 0.5 | screened |
| cavity-face tension of NANOG-high cells | ×3 | fitted rule: it makes the layering |
| reaction clock | 3, z = 0.4 (Codex's `maturation_clock`) | screened |
| unequal inheritance | 5% from 32 cells, a random draw per division | screened; in tension with the equation-driven identity strategy |
| commitment time | 0.5 (frozen reference: 8) | screened on the two late litters |
| ligand gain | 1.15 from t = 16 | a hand-set time switch |

**Tuning histories 1313 and 1314** (the arm itself, t = 27, 128 cells; all runs clean).

- ICM-class fates, NANOG / GATA6 / undecided %, mean of the two: 6 / 2 / 92 at 32–63 cells; 30 / 39 / 31 at 64–89;
  42 / 52 / 6 at 90–119; 45 / 54 / 1 at 120 and above. End balance 32 / 66 and 58 / 42.
- Late-block effect on the NANOG-high share of all cells: +0.16 and +0.15 for `032514_R4` (embryo +0.16); +0.20 and
  +0.27 for `051514_R3` (embryo +0.23).
- Agreement with the 32-cell ancestor 0.77 and 0.77, at the shuffled level.
- Strictly inside cells 14.8 and 16.2 at 64 cells, 21.8 and 28.4 at 128 cells; inner mass opposite the cavity
  (cosine −0.98, −0.99); cavity 486 and 468 pL.
- At the end the deep cells are 9 and 11, all NANOG-high; the lining inside cells are 0 NANOG / 27 GATA6 and 3 / 18.
- With the block from t = 18.25 the strict inside count at 128 cells is 3.1 and 13.0 lower, and 5 and 8 NANOG-high
  cells sit in the lining.

**Histories 1311, 1312 and 1315** (seen in earlier studies, not used to choose these settings).

The arm itself and its two late blocks were run on these three before drafting the forecasts (exploratory batch
`k2`, all runs clean).

- ICM-class fates over all five histories 1311–1315, NANOG / GATA6 / undecided %: 4 / 2 / 95 at 32–63 cells;
  29 / 34 / 37 at 64–89; 43 / 49 / 7 at 90–119; 48 / 50 / 1 at 120 and above. End NANOG-high share of ICM-class cells
  0.47, 0.50, 0.32, 0.59, 0.58.
- Agreement with the 32-cell ancestor against the shuffled 95th percentile: 0.71 / 0.77, 0.75 / 0.75, 0.77 / 0.77,
  0.77 / 0.77, 0.89 / 0.79.
- Strictly inside cells at 64 cells 16.0, 16.2, 14.8, 16.2, 15.5; at 128 cells 21.8, 22.3, 21.8, 28.4, 27.1. Inside
  cells at 128 cells 32–35. Cosine −0.98 to −1.00. Cavity 468–486 pL.
- Deep cells 15, 8, 9, 11, 22, all NANOG-high. Decided lining cells GATA6-high: 18 of 19, 20 of 25, 27 of 27, 18 of
  21, 16 of 16.
- Block from t = 19.0 (`032514_R4`), effect on all cells: +0.27, +0.24, +0.16, +0.15, +0.11; mean +0.19 (embryo
  +0.16). Strict inside count at 128 cells changes by −2.6, 0.0, +0.9, −6.4, −8.7.
- Block from t = 18.25 (`051514_R3`): +0.38, +0.38, +0.20, +0.27, +0.16; mean +0.28 (embryo +0.23). Strict inside count
  at 128 cells changes by −3.9, −6.7, −3.1, −13.0, −1.2. NANOG-high lining cells, control → block: 1 → 10, 5 → 13,
  0 → 5, 3 → 8, 0 → 6.
- The lens crossing flag is 1 in 1311, 1312 and 1315. No step was rejected.

Read after these runs, the late-block match is looser history by history than on the tuning pair: the block from
t = 18.25 gives +0.16 to +0.38 against the embryo's +0.23, though the five-history means are within 0.05 of the embryo.

**Two readings made on 15 December for a review, after the design was fixed** (post hoc;
`reviews/2026-12-15-claude-unified-model-deep-review.md`).

- Trophectoderm-class cells (84–92 of 128) carry NANOG-high and GATA6-high labels in the same proportions and at the
  same times as ICM-class cells, and convert under the blocks alike. The all-cell block effect is therefore mostly a
  reading of trophectoderm-class cells.
- In the four open calibration litters the inner-mass share of the embryo is higher under the MEK block at equal
  total cell number (0.27 → 0.47, 0.19 → 0.36, 0.31 → 0.41, 0.26 → 0.38). In the exploratory runs the ICM-class
  number does not change under the late blocks.

On 15 December the user made the inner-mass-only reading the standard for the position-gate work that follows this
study. This study keeps the all-cell block effect that its configuration was tuned on. The block effect on ICM-class
cells is reported from the saved per-run counts and is not scored.

**The same identity and signalling settings on a cheaper mechanics base** (`k1/combo115`, five histories 1311–1315,
27 clean runs).

- ICM-class fates, mean of five: 3 / 2 / 95, 28 / 35 / 37, 40 / 49 / 10, 47 / 49 / 3. End NANOG share of ICM-class
  cells 0.50, 0.43, 0.29, 0.60, 0.58.
- Block effects, all cells: `041114_R5` +0.54 and `072814_R3P` +0.54 (every cell NANOG-high in every early-block
  run); `032514_R4` +0.18 (per history +0.13 to +0.24); `051514_R3` +0.27 (+0.23 to +0.33). Error over the four
  litters 8.9 points.
- Agreement with the 32-cell ancestor 0.61, 0.77, 0.82, 0.80, 0.76 against shuffled 0.78, 0.77, 0.82, 0.75, 0.79.

**Run-to-run noise.** Identical GPU runs of the mechanics lead differ after 32 cells: strict inside counts by up to
about 6 cells at 128 cells, fates by up to 2 cells.

**The embryo.**

- ICM fates by stage (open Saiz table; EPI / PrE / double-positive plus double-negative, %): 15.0 / 1.4 / 83.6 at
  32–64 cells; 17.0 / 35.0 / 47.9 at 64–90; 37.9 / 50.3 / 11.8 at 90–120; 48.1 / 47.3 / 4.6 above 120.
- MEK-block effect on the EPI share in the four calibration litters (`saiz_coupled_calibration.observed()`):
  `041114_R5` +0.688, `072814_R3P` +0.396, `032514_R4` +0.161, `051514_R3` +0.231. The calibration's noise floor is
  about 7 points. The exposure-hours baseline scores 13.8 points and the frozen reference model 7.2.
- Inside cells: 11 at 32 cells and 22 at about 62 cells (Niwayama et al. 2019). ICM 23–46 cells at 124–144 cells.
- Cavity 335–525 pL at E4.0 (Ryan et al. 2019).

**A limit known in advance.** The two early litters start at nearly the same stage and differ by 0.29 in the embryo.
If an early block converts every cell, their two errors sum to 0.29 whatever the control is, so the four-litter error
cannot fall below 7.3 points.

## Design

**Configuration.** The table above, frozen as literals in the runner and run through the screen's own `run_one`
unchanged. The tests assert that it equals the exploratory arms. No model file is edited.

**Histories.** 1501–1505. No run, check or test in this project has used them (searched the benchmark sources, the
tests and the output folders on 15 December). The subset 1501, 1502 carries the early blocks, the repeat and the fine
step.

| arm | change | histories |
|---|---|---|
| `control` | none | 1501–1505 |
| `block_032514_R4` | signal gain 0 from t = 19.0 | 1501–1505 |
| `block_051514_R3` | signal gain 0 from t = 18.25 | 1501–1505 |
| `block_041114_R5` | signal gain 0 from t = 10.0 | 1501, 1502 |
| `block_072814_R3P` | signal gain 0 from t = 12.125 | 1501, 1502 |
| `control_repeat` | the control, run again | 1501, 1502 |
| `control_fine` | the control at step 0.0625 | 1501, 1502 |

23 runs, each from the zygote to t = 27 (128 cells from t = 24.625), step 0.125, GPU energy gradient, three at a time (a fourth slot on the card is left to exploratory screens).

**Block start times** are the litters' start stages on the model's cell-number clock, as in the exploratory runs.
Every run is read at t = 27, not at each litter's own end time: no division happens after 128 cells and labels were
static from about t = 26 in the exploratory runs.

## Readings

- **Clean run.** No error; reached t = 27 with 128 cells and the geometry record; ligand conservation error at most
  1e-9; the lens water ledger's residual at most 0.01 pL in size; 96 unequal divisions.
- **ICM-class cells** are the cells whose saved class is ICM. **Labels** are the model's NANOG-high, GATA6-high and
  undecided labels.
- **Stage table.** For each bin of the embryo's cell number (32–63, 64–89, 90–119, 120 and above): the mean over
  saved steps of the NANOG / GATA6 / undecided share of ICM-class cells. The study's value is the mean over the five
  control histories.
- **End balance.** The NANOG-high share of ICM-class cells at t = 27.
- **Clonality.** Among decided ICM-class cells at t = 27: the share carrying the majority label of their 32-cell
  ancestor, against the 95th percentile of the same share over 2,000 shuffles of the labels (NumPy generator seeded
  with 20261215).
- **Block effect.** The NANOG-high share of all cells at t = 27, mean over the block's histories, minus the control
  mean over the same histories. The embryo value is the litter's effect on the EPI share. The four-litter error is
  the mean absolute difference, in points.
- **Inside cells.** Strict: no face on the outside surface. Inside: outside face under 10 µm². Counts are means over
  the saved steps with 64 or with 128 cells.
- **Side.** The cosine between the centroid of the inside cells and the cavity's centroid, both from the embryo
  centre; mean over the 128-cell steps. −1 is opposite the cavity.
- **Layers at t = 27.** Deep: inside cells with a cavity face of at most 10 µm². Lining: inside cells with more.
- **Cavity.** The water volume at t = 27.

## Items and forecasts

"≥4/5" counts the five control histories. An item is unscored if a run it needs is not clean.

| item | claim | forecast |
|---|---|---|
| K1 | all 23 runs are clean | 0.65 |
| K2 | at least 80% of ICM-class cells are undecided at 32–63 cells in ≥4/5 | 0.93 |
| K3 | the 64–89 stage mean is within 10 points of the embryo on all three shares | 0.15 |
| K4 | the 90–119 stage mean is within 10 points of the embryo on all three shares | 0.80 |
| K5 | the 120-and-above stage mean is within 10 points of the embryo on all three shares | 0.85 |
| K6 | the end NANOG-high share of ICM-class cells is between 0.35 and 0.65 in ≥4/5 | 0.60 |
| K7 | agreement with the 32-cell ancestor is at most the shuffled 95th percentile plus 0.02 in ≥4/5 | 0.55 |
| K8 | both late-block effects are within 0.07 of the embryo's | 0.60 |
| K9 | the block from t = 18.25 has a larger effect than the block from t = 19.0 | 0.95 |
| K10 | every early-block run ends with at least 98% of cells NANOG-high | 0.92 |
| K11 | the four-litter effect error is at most 10 points | 0.60 |
| K12 | the four-litter effect error is at most 13.8 points (the exposure-hours baseline) | 0.95 |
| K13 | at least 18 strictly inside cells at 64 cells in ≥4/5 | 0.04 |
| K14 | 23 to 46 inside cells at 128 cells in ≥4/5 | 0.92 |
| K15 | at least 20 strictly inside cells at 128 cells in ≥4/5 | 0.65 |
| K16 | the inner mass is opposite the cavity (cosine at most −0.9) at 128 cells in ≥4/5 | 0.93 |
| K17 | the cavity is 335–525 pL at t = 27 in all five | 0.95 |
| K18 | at least 4 deep cells, at least 80% of the decided ones NANOG-high, in ≥4/5 | 0.88 |
| K19 | at least 70% of the decided lining cells are GATA6-high in ≥4/5 | 0.82 |
| K20 | the block from t = 18.25 lowers the strict inside count at 128 cells by at least 4 on average | 0.62 |
| K21 | under that block more NANOG-high cells sit in the lining than in the control, in ≥4/5 | 0.88 |
| K22 | the repeat's end NANOG-high share of all cells is within 0.03 of the first run in both histories | 0.78 |
| K23 | the fine step's end NANOG-high share of all cells is within 0.05 of the control in both histories | 0.40 |
| K24 | the fine step's strict inside count at 128 cells is within 8 of the control in both histories | 0.80 |

**Not blind.** Every forecast was set after reading the exploratory runs above. The new histories are blind: nothing
was run on them before registration.

**Near-forced items.** K9 (an earlier block acts on fewer committed cells), K10 (with no signal and no committed
GATA6 cells every cell becomes NANOG-high), K12 and K17 (the pump sets the volume). They are included so that a
failure is recorded, not as tests of the model.

**Not scored, reported per run:** rejected steps, the lens crossing flag, the share of the cavity surface on the
embryo's outside, and wall time. The cavity touches the outside surface by small areas under the soft seal in every
exploratory run.

## Reasoning

- **K1 (0.65).** All 17 exploratory runs of batch `k2` were clean, and so were three fine-step runs of the
  mechanics lead. One run of the search (another arm) failed in a power-cell fit after a division. 23 runs at about
  0.98 each.
- **K2 (0.93).** 92–99% undecided at 32–63 cells in five of five histories.
- **K3 (0.15).** The five-history mean at 64–89 cells is 29 / 34 / 37 against 17 / 35 / 48: NANOG-high 12 points over
  and undecided 11 under. I expect it to fail.
- **K4 (0.80), K5 (0.85).** Five-history means within 6 points on every share. One GATA6-heavy history such as 1313
  moves a mean by about 3 points.
- **K6 (0.60).** Four of five in the band so far, with one at 0.32 and two at 0.58–0.59.
- **K7 (0.55).** Four of five pass, three of them exactly at the shuffled level, so the margin of 0.02 carries it.
- **K8 (0.60).** Lowered from 0.75 after the three-history check. The five-history means are +0.19 and +0.28, within
  0.03 and 0.05 of the embryo, but single histories range from +0.11 to +0.38, so a mean of five can miss by 0.07.
- **K9 (0.95).** The earlier block is larger in every history run so far.
- **K10 (0.92).** Every early-block run on the cheaper base ended with every cell NANOG-high.
- **K11 (0.60).** The early litters alone contribute 0.29 to the sum of errors, so the late pair must sum to 0.11 or
  less. On the five histories run so far they sum to 0.07.
- **K12 (0.95).** Fails only if the late pair's errors sum to more than 0.26.
- **K13 (0.04).** 14.8–16.2 in five of five histories; the threshold is 18. I expect it to fail.
- **K14 (0.92).** 32–35 in five of five.
- **K15 (0.65).** Five of five so far, but three sit at 21.8–22.3 and the run-to-run spread at 128 cells is about 3.
- **K16 (0.93), K17 (0.95).** Cosine −0.98 or beyond and 468–486 pL in every run.
- **K18 (0.88), K19 (0.82).** Five of five on both. The lowest lining share is 0.80 against the threshold 0.70.
- **K20 (0.62).** Mean change over five histories −5.6 cells (−1.2 to −13.0), with single differences uncertain by
  about 4.
- **K21 (0.88).** More NANOG-high lining cells under the block in five of five histories.
- **K22 (0.78).** Replicates of the mechanics lead differed by at most 0.015 in the all-cell share.
- **K23 (0.40).** Half-step runs of the layering lead moved the share by 0.055, 0.032 and 0.007.
- **K24 (0.80).** The same runs moved the strict inside count by 1.7, 0.4 and 4.6.

## Interpretation fixed in advance

- **K2, K4, K5, K8 and K16 hold.** The lead's identity timing, late signalling response and one-sided mass carry to
  unseen histories. It becomes the working coupled model, with its hand-set parts listed as debts.
- **K3 fails.** Expected: NANOG-high cells appear about one stage early. The gain switch at t = 16 is the suspect.
- **K6 or K7 fails.** The end balance or its independence from lineage depends on the unequal-inheritance draws of
  particular histories. The draw would need a mechanistic replacement before any further tuning.
- **K8 fails with K4 and K5 holding.** The late-block match was tuning on two histories. Commitment time 0.5 goes
  back into the search.
- **K11 fails with K8 holding.** Nothing new: the early blocks set the floor at 7.3 points.
- **K13 fails.** Expected: the inside count at 64 cells is still short of the embryo's 22. Retention between 32 and
  64 cells remains the open shape problem.
- **K14–K16 fail.** The mechanics lead does not carry to new histories and is the first thing to re-examine.
- **K18 or K19 fails.** The layering rule is history-dependent. It is a fitted rule and would be replaced, not tuned.
- **K20 and K21 hold.** Fates act on shape through the layering rule: more NANOG-high cells means fewer cells that
  tolerate the cavity face. Against the open calibration litters this looks wrong-signed: there the inner mass is
  larger under the block (see the readings of 15 December above). The layering rule would be replaced, not tuned.
- **K22 fails.** Run-to-run noise in fates is larger than the two cells seen so far, and every fate reading here
  carries that band.
- **K23 or K24 fails.** The lead is not converged in the time step, and no claim from it is settled until it is.

## Rules

- **Registration and runs.** The study is registered before any outcome. Each run happens once. Failures are kept
  and none is rescued.
- **The build check** runs history 1316 through the study's own run path to t = 11 (40 cells), for the control, the
  fine step and an early block, on the CPU. It asserts only plumbing: the saved options, windows and time step, the
  cell number, the count of unequal divisions, ligand conservation, and that the readings run. It prints no outcome.
- **The dry run** of the scorer and the verifier used archived exploratory runs of 1313 and 1314 relabelled as study
  runs (scratch only). Both agreed.
- **The verifier** was written before outcomes and is pinned. It imports nothing from the study.
- **Pinned files:** this protocol, the runner, the verifier and the tests; the screen's runner
  (`benchmarks/explore_retention.py`) and every chassis runner and model file the runs import; Codex's
  `benchmarks/mouse_blastocyst_mechanics.py` (the reaction clock); `benchmarks/saiz_coupled_calibration.py`.
- **Held-out data.** Only the four calibration litters' means are read, through the pinned loader. The late Saiz
  litters stay closed.
