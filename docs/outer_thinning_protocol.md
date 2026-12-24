# Outer-layer thinning: protocol (outer-thinning-v1)

Drafted, built and registered 11 December 2026 before any outcome. Runner `benchmarks/outer_thinning.py`; tests
`tests/test_outer_thinning_study.py`; independent verifier `reviews/2026-12-11-claude-outer-thinning-verify.py`,
written before outcomes.

## Question

In sealed-outer-layer-v1 and seal-contractility-v1, the seal kept 18–25 inner cells, but every one of them lined
the cavity. They formed a thin cap on one side, and the cavity stayed near the centre (depth 0.035–0.13). I
suggested that the model's cells might not be able to thin into a one-cell mural wall. The sealed runs already
answer that:

- the cell layer around the cavity is about 10 µm thick, and the cavity holds about half the embryo's volume;
- a cell of 4.2 pL is 20 µm across when round;
- where the wall is thinnest it measures 2.3–7.4 µm, so a single cell there would be 570–1,850 µm² in area.

**Outer cells do thin.** What is missing is a thicker inner cap. For depth 0.15, the far wall must exceed the
near wall by about 16 µm, so the inner cells must bunch into a cap roughly one cell thick at its pole. Outer cells
would then line more of the cavity, in place of inner cells.

**Why this has not happened.** In the model's energy, outer cells should wedge between an inner cell and the
cavity when an inner cell's cavity face costs more than an outer–inner face plus an outer–cavity face. The
tensions are 0.70 × (1 + 0.25 × mean ρ) between cells and 0.85 against the cavity.

- **Base model:** 0.85 against 1.55. The inequality fails, so the cap only partly wets.
- **Contractility:** the inner cavity face costs 1.70 at m = 1 and 2.55 at m = 2, so outer cells should have
  wedged in. Yet nothing moved.

Something other than the tensions holds the lining. The seal is the suspect. Each step, any sealed cell that has
gained a surface face is moved 3% towards the embryo's centre, up to 30 times, which pushes it back onto the
cavity. The early seal runs made 216–608 such nudges. An outer cell that pushes under an inner cell lifts it
towards the surface, and the nudge puts it back.

This study asks:

- **Outer spreading:** does making outer cells' cavity faces cheaper (the thinning test as agreed) let outer cells
  take over the lining and leave a one-sided inner mass?
- **The nudge:** does removing the seal's centre nudge?
- **Both together**, and both with inner contractility.

## Rule

Every arm is the seal arm of sealed-outer-layer-v1: radial divisions at 8→16 and 16→32, unequal polarity
inheritance, apolar surface tension k = 0.725, and the seal (once a cavity body exists, an inner cell and its
descendants may not gain a surface face). Three changes are applied, singly or together.

1. **Outer spreading, f.** Outer cells' cavity faces carry tension × f, through the model's own parameter
   `body_outer_face` (used at 0.5 in inner-cells-v1). Here f = 0.6.
   - The reason: if two cavity faces cost less than one outer–outer face (2 × 0.85 f < 0.875 at ρ = 1), the
     cavity would favour opening outer–outer junctions. At f = 0.5 that margin is 0.85 against 0.875; at 0.6 it
     is 1.02.
   - With f = 0.6, an outer cell wedging in costs 1.21 against an inner cavity face of 0.85, so the cap still
     only partly wets.
2. **No nudge.** The seal keeps its rule: a relaxation step that would give a sealed cell more surface face than
   it has is rejected. But nothing moves an exposed sealed cell. Apolar surface tension still favours its return.
3. **Contractility, m = 1.** Each cell's cavity faces carry × (1 + m(1 − polarity)), as in seal-contractility-v1.
   With f = 0.6, an inner cavity face then costs 1.70 against 1.21, so outer cells should wedge in.

**Robustness rule, all arms.** Sometimes the energy gradient fails because a cell vanishes under the gradient's own
perturbation (the `TypeError` of seal-contractility-v1). The step then makes no move, and the event is counted. It
cannot change a run that would otherwise have finished.

| arm | f | nudge | m |
|---|---|---|---|
| spread | 0.6 | yes | 0 |
| free | 1 | no | 0 |
| spread_free | 0.6 | no | 0 |
| spread_free_c | 0.6 | no | 1 |

Comparison runs, pinned and not rerun: sealed-outer-layer-v1 seal-early (f = 1, nudge, m = 0), the same
histories. Already known: seal-contractility-v1 sc2-early (f = 1, nudge, m = 1) moved nothing in its three
finished runs.

Tests show:

- with f = 1, the nudge and m = 0 the runner equals the seal arm exactly;
- without the nudge, no nudge is made and the seal still acts;
- contractility acts only once bodies exist;
- the model's relaxation is restored after every move.

## Design and measures

Frozen reference model, one-clock settings, early clock (pump from 32 cells), histories 1311–1315, step 0.125,
end 34.5, 64 cells, controls only, 20 runs. Couplings on: moving cells, cavity as a pocket body, shell envelope,
ligand compartment, fates, pump capacity. GPU energy gradient on the GTX 1080 Ti, 4 workers, low priority. Build
check: history 1316 at step 0.5, every arm, no outcome printed.

Measures at the end unless stated:

- **Cell counts.**
  - Inner cells (no surface face) at 32, 44 and 64 cells, at t = 28.1 and at the end.
  - Inner cells lining the cavity, and inner cells off the cavity (inner minus lining).
  - Sealed cells.
- **Lining.** The inner share of the cavity's faces, by count and by area.
- **Placement.** Depth (cavity centre's distance from the embryo centre over the embryo radius), the inner side
  cosine, and the near and far wall thickness.
- **Outcome measures.** One-sided mass: at least 8 inner cells, side cosine ≤ −0.5 and depth ≥ 0.15. Also cavity
  water and NANOG-high count.
- **Solver counters.** Nudges, seal rejections, breaches, rejected steps, gradient skips, contractility steps.

## Forecasts

"In at least 4 of 5" applies unless stated. "Comparison" means the seal-early run of the same history.

| | statement | p |
|---|---|---|
| T1 | all 20 runs complete and clean | 0.05 |
| T2 | spread: one-sided inner mass | 0.10 |
| T3 | free: one-sided inner mass | 0.10 |
| T4 | spread_free: one-sided inner mass | 0.20 |
| T5 | spread_free_c: one-sided inner mass | 0.25 |
| T6 | at least one arm gives a one-sided inner mass (T2–T5) | 0.35 |
| T7 | spread_free_c: at least 3 inner cells off the cavity | 0.40 |
| T8 | spread: at least 3 inner cells off the cavity | 0.15 |
| T9 | free: inner cells at least the comparison's minus 2 | 0.50 |
| T10 | spread: more cavity water than the comparison | 0.55 |
| T11 | spread: lower inner share of the cavity's faces (count) than the comparison | 0.55 |
| T12 | spread_free_c: deeper cavity than the comparison | 0.50 |
| T13 | every arm: NANOG-high within 3 of the comparison | 0.75 |

**Reasoning.**

- **Spreading alone.** It is a weaker push than the contractility that already failed, and it acts against the
  same nudge (T2, T8). But it acts on unsealed outer cells, which are free to move. More outer lining means more
  pumping (T10, T11), which only outer cells do.
- **Without the nudge.** If the nudge holds the lining, removing it frees the cap; if not, nothing changes (T3,
  T4). Removing it may also cost inner cells, because exposed sealed cells are no longer pushed back (T9).
- **The strongest arm** has both a favourable wedge and no nudge (T5, T7, T12). The guarded descent's single small
  step per move may still be too slow over the ~25 time units after the cavity opens.
- **Fates** have not followed position in any shape study (T13).
- **Clean runs.** Early seal runs all touched the embryo surface, and contractility failed in 5 of 15 runs (T1).

## Scoring of failed runs (fixed now)

- A run that fails is kept and not rerun.
- An item over an arm is scored when its outcome is the same whatever the arm's failed runs would have shown.
  - It is true when at least 4 finished runs satisfy it.
  - It is false when the finished runs that satisfy it, plus the failed runs, are fewer than 4.
  - Otherwise it is unscored.
- T6 is true when any arm's item is true, and false when all four are false.
- T13 is true when all four arms' items are true, and false when any is false.
- T1 is false if any run fails or is unclean.

## Rules of the study

One run of each job; failures kept; no rescue; post hoc analysis labelled. Not blind: the design follows from the
last three studies' outcomes, and the comparison runs are known. The seal, radial divisions, spreading and
contractility are imposed rules. A pass shows what this combination does, not that the embryo uses it.
