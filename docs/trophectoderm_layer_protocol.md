# Trophectoderm/ICM layer, stage 1: protocol (trophectoderm-layer-v1)

Drafted, built and registered 12 December 2026 before any outcome. Design: `docs/trophectoderm_layer_design.md`.
Runner `benchmarks/trophectoderm_layer.py`; tests `tests/test_trophectoderm_layer_study.py`; independent verifier
`reviews/2026-12-12-claude-trophectoderm-layer-verify.py`, written before outcomes. The runs start once
outer-thinning-v1 releases the GPU.

## Question

The model has no inside/outside identity, and its EPI/PrE decision runs in all cells. This study adds the first
stage of a trophectoderm/ICM layer and asks three questions.

1. **Shape → identity.** Driven only by the model's own positions and polarity, does a Hippo–YAP switch give TE
   outside and ICM inside? How long does it lag behind changes of position?
2. **Identity → signalling.** When TE cells stop secreting FGF4, so that it comes only from the ICM, does the ICM
   still split into NANOG-high and GATA6-high cells?
3. **Feedback to shape.** Does that change the cavity?

## Rule

Each cell carries y (nuclear YAP), u (TE programme) and v (ICM programme). Both daughters inherit them unchanged.

- **Before compaction (t < 4.5):** y = 1 and u = v = 0.
- **From t = 4.5,** with p the cell's own polarity held over each step:

      dy/dt = (p − y)/0.5
      du/dt = (A(y) R(v) − u)/1.5
      dv/dt = (A(1 − y) R(u) − v)/1.5
      A(x) = x²/(x² + 0.5²),   R(x) = 1/(1 + (x/0.2)²)

  The equations are integrated by RK4 with 8 substeps per model step.
- **Classes.** TE: u > 0.4 and u > v. ICM: v > 0.4 and v > u. Otherwise unresolved.
- **What the switch does on its own** (checked on the equations before registration, with no model run):
  - steady states u = 0.8 when polar and v = 0.8 when apolar;
  - identity is kept only near p = 0.5;
  - after a step change in polarity the class flips in 4.0 units.
- **The FGF4 rule (fgf arms only).** Each cell's FGF4 secretion capacity is multiplied by R(u) at every network step,
  so a full TE cell secretes about 6%.
  - Uptake and receptors are unchanged.
  - The stored secretion capacities are not altered, so they still halve at division as before.

The layer is passive without the FGF4 rule. Tests show:

- with the rule off, the run equals the chassis without the layer, exactly (dt 0.5, history 1316, to t = 10);
- the rule scales secretion only, by R(u), and only after compaction;
- daughters inherit the layer state;
- the equations' steady states and flip time are as stated.

| arm | chassis | FGF4 only from the ICM |
|---|---|---|
| ref_layer | frozen reference, early clock (equals oriented-division-v1 none-early) | no |
| ref_fgf | the same | yes |
| rad_layer | radial divisions at 8→16 and 16→32, unequal inheritance, embryo surface sign k = 0.725, late clock (equals oriented-division-v1 radial_polar-supply) | no |
| rad_fgf | the same | yes |

**Why the radial chassis.** The default model has only 2–5 inner cells at 32 cells and loses them to the early
cavity. The radial late-cavity chassis keeps 19–22 inner cells at 64 cells (oriented-division-v1), so the ICM-only
FGF4 rule has an ICM to act on. Its division axis is imposed.

## Design and measures

- **Settings.** Histories 1311–1315, step 0.125, end 34.5, 64 cells, 20 runs.
- **Couplings on:** moving cells, cavity as a pocket body, shell envelope, ligand compartment, fates, and the
  reference commitment memory.
- **Hardware.** GPU energy gradient on the GTX 1080 Ti, 4 workers, low priority.
- **Build check.** History 1316 at step 0.5, every arm in full (1 worker), through the summary and the scorer, with no
  outcome printed.

Marks are the last 16-cell sample, t = 9.125 (32 cells), 12.125, 18.625 (64 cells), 28.125 and the end. Inner cells
have no surface face.

Measures per run:

- **Identity by position at each mark:** TE, ICM and unresolved cells among outer and among inner cells.
- **Labels of ICM-class cells:** NANOG-high, GATA6-high or undecided. All-cell labels too, for comparison with
  earlier studies.
- **Changes of position after compaction**, held for at least 1 unit before and after while the cell exists: whether
  the cell takes the matching class (TE outside, ICM inside) within 3 units.
- **Cavity:** water, opening time and depth at the end.
- **Passivity check, not scored.** Inner counts and labels at the marks should equal the archived runs of the same
  chassis (verifier).

"In at least 4 of 5 histories" applies unless stated. "Fewer" and "higher" compare the two arms in the same history.
An item over an arm is scored only when all five of its runs (and of any arm it compares with) finish; otherwise it
is unscored.

## Forecasts

| | statement | p |
|---|---|---|
| L1 | all 20 runs complete, clean and aligned | 0.45 |
| L2 | rad_layer, 64 cells: at least 90% of inner cells ICM and at least 90% of outer cells TE | 0.70 |
| L3 | rad_layer, 32 cells: fewer than half of the inner cells ICM yet | 0.85 |
| L4 | ref_layer, pooled: at least half of the cells that move outward after t = 9.125 are TE within 3 units (false if none move) | 0.50 |
| L5 | ref_fgf: fewer GATA6-high cells (all cells) at the end than ref_layer | 0.80 |
| L6 | rad_fgf, 64 cells: the ICM holds at least 2 NANOG-high and at least 2 GATA6-high cells | 0.45 |
| L7 | rad_layer, 64 cells: the same | 0.70 |
| L8 | rad_fgf, 64 cells: higher NANOG-high share among decided ICM cells than rad_layer | 0.75 |
| L9 | ref_fgf: cavity water at the end within 10% of ref_layer | 0.75 |

**Reasoning.**

- **A lag at 32 cells (L3).**
  - On the radial chassis every inner cell at 32 cells is born at 16→32, between t = 7.5 and 9.0, from an outer
    mother in the TE state.
  - The flip takes about 4 units after polarity drops, so at t = 9.125 most inner cells are still TE or unresolved.
  - By 64 cells they have had about 10 units (L2). Cells packed inside after about t = 14 may still lag.
- **Cells pushed out (L4).**
  - Inner cells that are still TE when pushed out match at once; ICM cells need more than 3 units.
  - On the early clock the cavity pushes cells out from t = 10 onwards, so the mix is uncertain.
- **FGF4 only from the ICM** lowers the total FGF4:
  - fewer GATA6-high cells overall (L5);
  - a more NANOG-high ICM (L8);
  - possibly no PrE at all (L6).

  With FGF4 from all cells, the ICM is mixed (L7). Fates act on the cavity only through where it opens, so its size
  should barely change (L9).

## Rules of the study

- One run of each job; failures are kept, with no rescue.
- Post hoc analysis is labelled.
- **Not blind.** The chassis outcomes are known.
- The switch constants h = 0.5, r = 0.2 and the 0.4 class threshold are model choices, not fitted. τ_y and τ are
  Codex's readout constants.
- The layer has no permanent commitment.
- The radial chassis imposes its division axis.
- Nothing here recalibrates identity. Scoring EPI/PrE on ICM cells against the Saiz litters is stage 3, and the
  user's decision.
