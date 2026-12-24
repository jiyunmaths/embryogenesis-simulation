# Trophectoderm/ICM layer, stage 1, version 2: protocol (trophectoderm-layer-v2)

Drafted, built and registered 12 December 2026 before any outcome. Design: `docs/trophectoderm_layer_design.md`.
Runner `benchmarks/trophectoderm_layer_v2.py`, which imports the switch and both chassis unchanged from
`benchmarks/trophectoderm_layer.py`. Tests `tests/test_trophectoderm_layer_v2_study.py`. Independent verifier
`reviews/2026-12-12-claude-trophectoderm-layer-v2-verify.py`, written before outcomes.

## Why a second version

trophectoderm-layer-v1 (`docs/trophectoderm_layer_protocol.md`) was registered on 12 December at 00:04 and withdrawn
at about 00:40, before any run, at the user's request. Codex's review found two flaws, and I confirmed both. The note
is in v1's output folder (`WITHDRAWN.md`).

1. **The position-change hold could be vacuous.** It applied only while the original cell existed, so a cell that
   moved and divided 0.125 units later was counted. A cell already in the destination class also scored as an
   instant match, mixing cells that were already matched with cells that converted.
2. **The FGF4 arms changed both where FGF4 comes from and how much.** TE cells keep about 6% of their secretion, so
   total FGF4 falls as well. Without a control at matched total secretion, an effect of location cannot be separated
   from an effect of amount.

Everything else is v1's: the questions, the switch and its constants, the chassis, the marks and the identity
measures.

## The switch (unchanged from v1)

Each cell carries y (nuclear YAP), u (TE programme) and v (ICM programme). Both daughters inherit them.

- **Before compaction (t < 4.5):** y = 1 and u = v = 0.
- **From t = 4.5,** with p the cell's own polarity held over each step:

      dy/dt = (p − y)/0.5
      du/dt = (A(y) R(v) − u)/1.5
      dv/dt = (A(1 − y) R(u) − v)/1.5
      A(x) = x²/(x² + 0.5²),   R(x) = 1/(1 + (x/0.2)²)

  The equations are integrated by RK4 with 8 substeps per model step.
- **Classes.** TE: u > 0.4 and u > v. ICM: v > 0.4 and v > u. Otherwise unresolved.
- **Flip time.** After a step change in polarity, the class flips in 4.0 units.
- **Passivity.** Without an FGF4 rule the layer is passive. v1's tests showed that the run equals the chassis exactly
  on both chassis, and v2's tests repeat this.

## Fix 1: position changes

A change of a cell's inside/outside status between two samples, after compaction (not at the cell's birth), counts
when all of the following hold:

- **Before.** For 1 unit, the cell, or its ancestor before it was born, held the old status.
- **After.** For 1 unit, the cell and all of its descendants hold the new status.
- **Visible.** The run lasts at least 1 unit past the change.

Each counted change is then classed:

- **Already matched:** the cell is already in the destination class (TE when it moves outside, ICM when inside). It is
  reported separately and is not a conversion.
- **Conversion candidate:** any other cell. It is converted at the first sample within 6 units at which the cell and
  all its descendants carry the destination class while all stay in the new position. If any returns first, or 6
  units pass, it is not converted.

The window is 6 units because the switch alone needs 4.0 units after a step change in polarity, and polarity itself
takes about a unit to change.

## Fix 2: FGF4 source versus amount

| rule | each cell's FGF4 secretion capacity is multiplied by |
|---|---|
| none | 1 |
| icm | R(u): TE cells keep about 6% (v1's rule) |
| matched | one factor f for every cell, at each network step: f = Σ s·N·R(u) / Σ s·N |

In the matched rule, s is the secretion capacity and N the NANOG concentration at the start of the step. So the total
secretion at the start of each step equals what the icm rule would give in the same state, spread over all cells.
In every rule:

- uptake and receptors are unchanged;
- the stored capacities are not altered, so they still halve at division.

| arm | chassis | FGF4 rule |
|---|---|---|
| ref_layer | frozen reference, early clock (equals oriented-division-v1 none-early) | none |
| ref_icm | the same | icm |
| ref_matched | the same | matched |
| rad_layer | radial divisions at 8→16 and 16→32, unequal inheritance, embryo surface sign k = 0.725, late clock (equals oriented-division-v1 radial_polar-supply) | none |
| rad_icm | the same | icm |
| rad_matched | the same | matched |

Tests show:

- the matched factor keeps the total flux equal to the icm total and is the same for every cell;
- the icm factor is R(u);
- the stored capacities are untouched;
- the layer is passive without an FGF4 rule, on both chassis, exactly (dt 0.5, history 1316, to t = 10);
- the position rule handles these cases:
  - a cell that moves and then divides counts only if both daughters keep the new position for the hold;
  - a cell already in the destination class is "already matched";
  - conversions are timed;
  - flickers, and changes too near the end of the run, are excluded.

## Design and measures

- **Settings.** Histories 1311–1315, step 0.125, end 34.5, 64 cells, 30 runs.
- **Couplings on:** moving cells, cavity as a pocket body, shell envelope, ligand compartment, fates, and the
  reference commitment memory.
- **Hardware.** GPU energy gradient on the GTX 1080 Ti, as many workers as memory allows (up to 4), low priority.
- **Build check.** History 1316 at step 0.5, every arm in full, through the summary and the scorer, with no outcome
  printed.

Marks are the last 16-cell sample, t = 9.125 (32 cells), 12.125, 18.625 (64 cells), 28.125 and the end (34.5). Inner
cells have no surface face.

Measures per run:

- identity by position at each mark;
- the labels of ICM-class cells, and all-cell labels;
- position changes and conversions, as defined above;
- the mean and range of the matched factor;
- cavity water, opening time and depth.

**Passivity check, not scored.** The layer-only arms are compared with the archived chassis runs (verifier).

"In at least 4 of 5 histories" applies unless stated. Comparisons between arms are made in the same history. An item
over an arm is scored only when all five of its runs, and those of any arm it compares with, finish.

## Forecasts

| | statement | p |
|---|---|---|
| M1 | all 30 runs complete, clean and aligned | 0.40 |
| M2 | rad_layer, 64 cells: at least 90% of inner cells ICM and at least 90% of outer cells TE | 0.70 |
| M3 | rad_layer, 32 cells: fewer than half of the inner cells ICM yet | 0.85 |
| M4 | ref_layer, pooled: of the cells that move outward after t = 9.125 and are not already TE, at least half convert to TE within 6 units (false if none) | 0.55 |
| M5 | ref_icm: fewer GATA6-high cells (all cells) at the end than ref_layer | 0.80 |
| M6 | rad_icm, 64 cells: lower NANOG-high share among decided ICM cells than rad_matched (source location matters) | 0.65 |
| M7 | rad_icm, 64 cells: higher NANOG-high share among decided ICM cells than rad_layer | 0.70 |
| M8 | rad_icm, 64 cells: the ICM holds at least 2 NANOG-high and at least 2 GATA6-high cells | 0.50 |
| M9 | rad_layer, 64 cells: the same | 0.70 |
| M10 | ref_icm: cavity water at the end within 10% of ref_layer | 0.75 |
| M11 | ref_matched: fewer GATA6-high cells (all cells) at the end than ref_layer (amount alone) | 0.80 |

**Reasoning.**

- **M2 and M3.** As in v1: inner cells born at 16→32 (t = 7.5–9.0) come from TE-state mothers and need about 4 units
  to turn ICM.
- **M4.** A cell pushed outside needs about a unit for its polarity to rise, then about 4 for the switch, so most
  conversions should fall within 6 units if the cell stays outside. How many such cells there are is uncertain.
- **Amount: less FGF4 overall.** Both the icm and the matched rule lower total secretion. That should give fewer
  GATA6-high cells (M5, M11) and a more NANOG-high ICM than with all cells secreting (M7).
- **Location (M6).** With the same total, FGF4 made inside the ICM should reach ICM cells at a higher level than FGF4
  spread over the whole embryo, which is mostly TE. That gives more GATA6-high cells in the ICM under the icm rule
  than under the matched rule.
- **Both fates in the ICM.** Under the icm rule, both fates in the ICM are uncertain (M8). With all cells secreting,
  the ICM is mixed (M9).
- **The cavity.** Fates act on the cavity mainly through where it opens (M10).

## Rules of the study

- One run of each job; failures are kept, with no rescue.
- Post hoc analysis is labelled.
- **Not blind.** The chassis outcomes are known, and v1's forecasts were written for the same arms.
- The switch constants are model choices. The layer has no permanent commitment, and the radial chassis imposes its
  division axis.
- The matched rule matches total secretion at the start of each step, not through the step.
- Nothing here recalibrates identity. ICM-only scoring against the Saiz litters is stage 3, and the user's decision.
