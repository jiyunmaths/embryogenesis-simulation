# Why the model has almost no inner cells: protocol (inner-cells-v1)

Claude, 10 December 2026. Requested by the user ("start with the inner-cell question").

## Question

A blastocyst has an inner cell mass at one pole of an off-centre cavity. The model ends as a single layer of cells
around a central cavity. Why, and does a tension difference between inner and outer cells keep an inner group?

## What the archived runs show (read before this protocol; not forecasts)

An inner cell is one with no face on the embryo surface. Counts from finished runs, 64 cells:

| Run set | Inner cells against cavity volume |
|---|---|
| one-clock-v1 `clock` control (cavity from t ≈ 18) | 11–16 at 60 pL, 1–6 at 440 pL, 0–2 at 620 pL, 0–1 at 800 pL |
| pump-capacity-v1 `supply` control (slower cavity from t ≈ 18) | 11–16 at 8 pL, 8–13 at 250 pL, 3–7 at 448 pL (end) |
| pump-capacity-v1 `early` control (cavity from 32 cells) | 2–5 at 15 pL (36 cells), 2–4 at 254 pL, 0 at 695 pL (end) |
| division-128-v1 control (128 cells, small cavity) | 33–37 of 128 at 170 pL |

So inner cells form by packing before the cavity (about a fifth of the cells at 64, a quarter at 128), are lost
steadily as the cavity grows, and barely form at all when the cavity opens at 32 cells.

## Reading to be tested

All cell–cell contacts cost the same (0.70), all cell faces on the embryo surface cost about the same (1.00, up to
1.15 with polarity) and all cell faces on the cavity cost the same (0.85). The embryo surface and a round cavity
have areas fixed by their volumes, so the only energy the cells can change is their total cell–cell area. A single
layer has the least of it. An inner group therefore costs energy at any cavity size, and the growing cavity only
makes room for the single layer. If this is right, an inner group needs a tension difference between cell classes.

## Arms (30 new runs, 64 cells, histories 1311–1315, step 0.125, end 34.5)

One factor each, using options the model already has (never used in a study; default 1). No model file is changed.

- **cohesion:** contacts between two inner cells cost half (`body_inner_cohesion = 0.5`).
- **face_low:** cavity faces of outer cells cost half (`body_outer_face = 0.5`), so an inner cell's cavity face is
  the dearer one.
- **face_high:** cavity faces of outer cells cost double (`body_outer_face = 2.0`), so an inner cell's cavity face
  is the cheaper one.

Each on two clocks of pump-capacity-v1: **early** (pump on at 32 cells, the current one-clock setting) and
**supply** (pump on at t = 18, when about 12 inner cells exist). The base with equal tensions is the ten control
runs of pump-capacity-v1, pinned and not rerun; their inner counts are in the table above.

Couplings on: moving cells, pocket-body cavity, shell envelope, ligand compartment, pump capacity, fates (recorded;
fate-to-mechanics coupling as in the reference). GPU: GTX 1080 Ti, 4 workers, low priority.

## Measures

Inner cells at t = 28.125 and at the end (and at every step); NANOG-high count and cavity water at the end; for the
largest cavity at the end its depth (centre distance over embryo radius), tissue thickness on its near and far
side, and the cosine between its direction and the mean direction of the inner cells (−1: opposite sides).
"One-sided inner mass": at least 8 inner cells, cosine ≤ −0.5, depth ≥ 0.15.

## Forecasts

| | Forecast | p |
|---|---|---|
| I1 | All 30 runs complete and clean | 0.55 |
| I2 | cohesion, early: at least 3 inner cells at the end in at least 4 of 5 histories (base 0) | 0.45 |
| I3 | cohesion, supply: at least 8 inner cells at the end in at least 4 of 5 (base 3–7) | 0.55 |
| I4 | face_low: inner cells at the end no more than base in at least 8 of the 10 runs | 0.70 |
| I5 | face_high, supply: at least 8 inner cells at the end in at least 4 of 5 | 0.60 |
| I6 | face_high, early: at least 3 inner cells at the end in at least 4 of 5 | 0.50 |
| I7 | early clock: no run of any arm ends with 10 or more inner cells | 0.70 |
| I8 | No arm on either clock gives a one-sided inner mass in at least 4 of 5 histories | 0.65 |
| I9 | NANOG-high count at the end within 3 of base in at least 24 of the 30 runs | 0.55 |
| I10 | Cavity water at the end within 2% of base in every run | 0.80 |

Reasons. An outer cell's surface face is paid for by whichever cell holds it, so joining the outer layer changes
only cell–cell and cavity-face energy. Cheaper inner–inner contacts reward staying in a group (I2, I3). If inner
cells' cavity faces are the dearer ones, moving to the outer layer saves energy, so face_low should not help (I4);
if they are the cheaper ones, a cavity-lining inner cell is held (I5, I6). On the early clock few inner cells exist
when the cavity opens and nothing in these arms makes new ones (I7). None of the arms gives the cavity a reason to
sit to one side of the group (I8). Inflow is pump-limited (I10). I1 is low because these options have not been run
at the fine step.

No outcome pilot. The coarse build check (history 1316, step 0.5, all six arm–clock pairs) prints no outcome.
Scoring: Brier over the ten. Independent verifier `reviews/2026-12-10-claude-inner-cells-verify.py`, written
before any outcome. The study runs once.

## Limits known in advance

The class "inner" is a cell's position at that moment, so the tension difference follows position and carries no
memory: a cell that touches the surface loses it at once. Embryos set the difference by polarity inherited at
division (apolar cells are about 1.5 times more contractile; Maître et al. 2016), which this study does not model.
The factors 0.5 and 2 are probes, not measured values. The cohesion and face options act only once a cavity body
exists. The embryo surface is a fixed-shape envelope, so outer cells cannot flatten the embryo outline. A passing
arm would show that the energy can hold an inner group, not that the embryo's mechanism is the one used.
