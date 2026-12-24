# FGF4 location controls: protocol (fgf4-location-controls-v1)

Registered before any outcome. Runner: `benchmarks/fgf4_location_controls.py`. Verifier (written before outcomes):
`reviews/2026-12-12-claude-fgf4-location-controls-verify.py`. Tests: `tests/test_fgf4_location_controls_study.py`.
Follows fgf4-source-location-v1 (`docs/fgf4_source_location_assessment.md`).

## Question

In fgf4-source-location-v1, FGF4 from the ICM at the normal total re-sorted NANOG/GATA6 labels in three of five
histories on the radial chassis. Each time it moved the ICM towards PrE, broke the clonal 32:32 and delayed labelling,
although it shifted the ICM's sensed level by only about 2%. The 1/1000-strength copy changed nothing.

Is that a location effect, or would moving the same secretion anywhere do the same?

## What v1's rule actually does (from v1's records)

- The rule weights each cell by R(u) and rescales to the all-cell total. It acts from compaction (t = 4.5), long
  before any ICM-class cell exists. The scale is 1.8 at t = 5, about 3.2 at 8 cells (t = 6) and 3.2–3.9 at 16 cells.
  So from 8 cells on, the least-polar cells (lowest u) secrete up to about three times their normal amount and the
  rest less.
- At 32 cells, factors span 0.22–2.82, and 12–14 of 32 cells have a factor above 1.
- Labels first form at t = 8.25–9.9. The label counts of v1's two arms part at t = 8.4–9.75.
- Every arm has the same division schedule: the cell addresses are identical at every step, so cells can be matched
  across arms by address.

## Design: move the same weights, change only where they go

At every network step, each source arm computes v1's weights w = R(u) from its own cells. It then gives those same
values to different cells and rescales to the all-cell total, exactly as v1 does:

    factor_i = w_placed(i) × S / S_placed,   S = Σ s N,   S_placed = Σ s N w_placed

**Effects of the rule.**
- The multiset of weights is the same in the reversed and random arms as in v1's ICM arm, at every step.
- The weights are recomputed every step from the run's own u.
- The total at the start of the step equals what every cell would secrete in the same state.
- While every weight is 1 (before compaction), the factor is exactly 1.

| arm | FGF4 secretion |
|---|---|
| `rad_all` | every cell, unchanged. v1's control, run again. |
| `rad_icmsrc` | v1's rule, unchanged: w = R(u), so the least-polar, ICM-like cells secrete most. v1's arm, run again. |
| `rad_mirror` | the same weights in reverse order: the cell with the highest u (most TE-like) gets the largest weight. |
| `rad_tesrc` | the TE-only rule w = R(v), the mirror image of v1's rule in the switch. ICM cells keep 6% of their weight. |
| `rad_rand1` | the same weights in a fixed random order: each cell has a random key drawn from its address (BLAKE2b of salt and address). The lowest key gets the largest weight. |
| `rad_rand2` | the same with a second salt. |

**What the arms isolate.**
- `rad_mirror` and the random arms are matched to v1's rule in inequality and timing; only placement differs.
  - The reversed arm is TE-biased.
  - The random arms are unrelated to position or class.
- `rad_tesrc` is the natural TE-only rule. It is not matched: v stays near 0 until inner cells exist, so the rule
  acts only from about t = 8. The redistribution is also milder (ICM cells near 0.08, the rest near 1.4).
- The random keys are fixed per cell and drawn fresh for each daughter. So the random set is uniform over the
  current cells and unrelated to lineage, but it turns over at division.

**Model.** Radial chassis only: radial divisions, unequal inheritance, embryo sign k 0.725, late clock (v1's `rad_*`
arms, v2's `rad_layer`).
- The reference chassis is left out: v1 showed it has no ICM while labels form.
- Histories 1311–1315; 6 arms; 30 runs.
- 64 cells, step 0.125 to t = 34.5, GPU energy gradient (declared).
- No model file is edited. The TE/ICM switch, its constants and v1's records are unchanged.

**Couplings on:**
- moving cells;
- cavity as a pocket body with the shell envelope;
- cavity ligand compartment;
- the reference commitment memory;
- identity contrast in contact tensions and pocket pressure;
- the TE/ICM switch. It is a read-out in `rad_all` and sets the weights in every source arm.

## Records added to v1's

**Per step up to 64 cells (t ≤ 18.625)**, for every cell:
- address;
- label;
- applied factor (exactly 1 in `rad_all`);
- sensed FGF4 level;
- the u and v the rule read.

## Measurements

All comparisons are with `rad_all` of the same history, run in this study.

- **Changed cells.** The cells whose NANOG/GATA6 label at 64 cells differs from the control, matched by address.
  - A change is *towards GATA6* when the label moves down the order NANOG-high > unlabelled > GATA6-high, and
    *towards NANOG* otherwise.
  - v1's 1/1000 arm changed no cell at any mark, so the floor is 0.
- **ICM NANOG share.** NANOG-high / (NANOG-high + GATA6-high) among ICM-class cells at 64 cells, with classes from u
  and v as in v1. Δshare is the arm's share minus the control's.
- **Lineage exposure** of a cell at 64 cells. This is the mean applied factor, over the steps with 4.5 < t ≤ 10, of
  the cell or of the ancestor it descends from at that step (the address that is its prefix).
- **Labelling time.** The first step with at least 90% of cells labelled; never reaching it counts as infinitely
  late.
- **Replay (categorical).** The following are all identical to v1's run of the same arm and history:
  - at every step, the addresses, inner flags, TE/ICM/unresolved classes and label counts;
  - at every mark, the labels.

  Floats are not compared; v1 showed the runs are not bitwise repeatable.

**Matching gate.** This is not a forecast. In every source run, the 99th percentile of |end-of-step mismatch| must
be ≤ 0.05, as in v1. If it is not, comparisons involving that arm are reported as provisional.

## Forecasts (scored)

| item | statement | P |
|---|---|---|
| C1 | All 30 runs finish clean (v1's completeness) and aligned: layer, sensed levels, source records and the per-step records. | 0.90 |
| C2 | Control replay: `rad_all` equals v1's `rad_all` in every category, in all five histories. | 0.92 |
| C3 | Effect replay: `rad_icmsrc` equals v1's `rad_icmsrc` in every category, in all five histories. | 0.80 |
| C4 | Random placement re-sorts labels: at 64 cells, at least one cell differs from the control in ≥4 of the 10 random runs. | 0.60 |
| C5 | Reversed placement re-sorts labels: the same in ≥2 of the 5 `rad_mirror` runs. | 0.70 |
| C6 | Reversed placement pushes the ICM towards EPI: `rad_mirror`'s Δshare is > 0 in more histories than it is < 0. | 0.60 |
| C7 | The TE-only rule pushes the ICM towards EPI: the same for `rad_tesrc`. | 0.45 |
| C8 | Random placement has no consistent ICM direction: \|mean Δshare\| over the 10 random runs is below \|mean Δshare\| of `rad_icmsrc` over its 5. | 0.70 |
| C9 | Cell-level dose response under random placement: pooled over the 10 random runs, cells changed towards GATA6 have a higher mean lineage exposure than cells changed towards NANOG. | 0.55 |
| C10 | Any redistribution delays labelling: labelling time is later than the control's in ≥6 of the 10 random runs. | 0.60 |

**Rules for undefined values.**
- A pair whose ICM NANOG share is undefined (no labelled ICM cell in either run) counts as < 0 for C6 and C7, and
  makes C8 false.
- C9 is false if either group of changed cells is empty.
- Changed cells need the same addresses in both runs. This is expected, because the division schedule is fixed. A
  run whose addresses differ from its control counts as unchanged for C4 and C5 and makes C9 false.
- In `rad_mirror`, cells with equal u (sisters just after division) are ordered by their position in the cell list.

**Reported, not scored.** Per run:
- changed cells at every mark;
- v1's label distance D = |ΔICM NANOG-high| + |ΔICM GATA6-high| at 64 cells;
- Δshare;
- the whole-embryo split;
- the labelling delay, and when the label counts first part from the control;
- the ICM/TE ratio of the sensed level relative to the control at 32 and 44 cells;
- the root-mean-square per-cell deviation of the sensed level from the control at t = 8 and at 32 cells;
- the rank correlation between factor and u at 32 cells (the placement check);
- for every source arm, the lineage exposure of cells changed towards GATA6 and towards NANOG;
- cavity water at the end.

### Reasoning behind the forecasts (before any run)

These forecasts are not blind: they know v1's outcomes and the v1 records quoted above.

- **Replays.** v1's controls matched v2 in every category at all 276 steps in ten of ten histories, despite float
  differences of up to 2e-6. The ICM-source runs may sit closer to tipping points, so C3 is less safe than C2.
- **What a cell feels.** With exchange about 125 times loss, a cell's own site sits above the mean by about
  (factor − 1)/125. That is about +1.6% at factor 3 and −0.6% at factor 0.2.
  - In v1's arm, the high-factor cells are clustered (the inner, ICM-like cells), so neighbours add to it.
  - In the random arms the per-cell excess is similar, but neighbours average out.
  - So random placement perturbs each cell nearly as much as v1's rule but shifts no class. I expect labels to
    re-sort in a similar set of sensitive histories (C4, C5 likely). 1312 and 1314 did not move in v1 and may stay
    put.
- **Direction.** If each cell's direction follows its own sensed level, then:
  - reversed placement starves the ICM and pushes it towards EPI (C6);
  - random placement pushes in no consistent direction (C8);
  - the cells that moved towards GATA6 carried more secretion (C9).

  Two things could break this:
  - global coupling: secretion is proportional to NANOG, so every switch changes the field for all cells;
  - a convex response to the spread of the field, which would favour GATA6 under any redistribution.
- **The TE-only rule** acts late and mildly, so it may move little or nothing (C7 near even).
- **Delay.** v1's arm delayed labelling in four of five histories. Any redistribution that pushes some cells against
  their clone's fate should slow the decision, so I expect delays to be common under random placement (C10).

## Interpretation fixed in advance

- **C3 false.** v1's re-sorting does not replay in every category. The location result is then not robust to the
  runs' float-level differences, and everything below is provisional.
- **C4 true and C8 true.** Re-sorting is a generic response to redistributing secretion at this inequality. The
  ICM's PrE direction in v1 is then tied to placement; C6 and C7 say whether reversing the placement reverses it.
- **C4 true and C8 false.** Random placement re-sorts labels and pushes the ICM towards PrE as consistently as v1's
  rule. Neither the re-sorting nor its direction is a location effect.
- **C4 false while `rad_icmsrc` re-sorts.** Re-sorting needs placement tied to position or class: a location effect.
  C5 says whether TE-biased placement also does it.
- **C9** says whether each cell's own secretion sets its direction (a cell-level dose response).
- **C10** says whether the delay in labelling is generic.

**For stage 3 (the Saiz recalibration with an ICM-only source):**
- If re-sorting is generic, the ICM split's difference between the ICM-source and every-cell models is within the
  model's sensitivity to any redistribution of secretion. Calibration should then treat it as model sensitivity.
- If it is location-specific, the ICM source moves the split in a directed way that the calibration must include.

## Rules

- The study runs once; a fix needs a new version.
- Failed runs are kept and reported. Post hoc analyses are labelled.
- The build check runs history 1316 at step 0.5 through every arm, the summary and the scorer, and prints no model
  outcome.
- Pinned files:
  - the runner and v1's runner;
  - the layer and chassis runners;
  - the model files;
  - this protocol, the verifier and the tests;
  - v1's ten `rad_all` and `rad_icmsrc` runs.
