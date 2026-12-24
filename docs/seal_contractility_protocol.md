# Seal and contractility: protocol (seal-contractility-v1)

Drafted, built and registered 11 December 2026 before any outcome. Runner `benchmarks/seal_contractility.py`;
tests `tests/test_seal_contractility_study.py`; independent verifier
`reviews/2026-12-11-claude-seal-contractility-verify.py`, written before outcomes. The runs start after
lumen-sign-v1 releases the GPU.

## Question

sealed-outer-layer-v1 kept every inner cell once the outer layer was sealed: 18–25 of 64 cells. But
every inner cell lined the cavity as a second layer. The cavity sat only slightly off-centre
(depth 0.04–0.13) and grew to half the volume or less, because only outer cells' faces pump.

In inner-cluster-v1, making apolar cells' cavity faces costly pushed inner cells out to the surface.
The seal now forbids that. In embryos, the contractility difference between inner and outer cells
steers where the lumen ends up (Dumortier et al. 2019). Inner cells are the more contractile (Maître
et al. 2016).

This study asks: with the seal in place, do inner cells that are contractile on the cavity pull back
from it, gather on one side, and let outer cells line (and pump into) an off-centre cavity?

## Rule

Every arm is the seal arm of sealed-outer-layer-v1:

- radial divisions at the 8→16 and 16→32 rounds;
- unequal polarity inheritance;
- apolar surface tension k = 0.725;
- the seal: once a cavity body exists, an inner cell and its descendants may not gain a surface face.

The new rule acts once a cavity body exists: each cell's cavity-face tension is multiplied by
(1 + m a), with a = 1 − polarity (the inner-cluster rule). It is applied in a runner subclass that
hands the changed tensions to the seal's relaxation step; no model file is edited. Tests show:

- m = 0 equals the sealed arm exactly;
- the rule acts only once bodies exist;
- the model's relaxation is restored afterwards.

| arm | m | apolar : polar cavity-face tension | clock |
|---|---|---|---|
| sc15 | 0.5 | 1.5 (the order Maître et al. measured) | early |
| sc2 | 1 | 2 | early and supply |
| sc3 | 2 | 3 | early |

Comparison runs, pinned and not rerun: sealed-outer-layer-v1 seal-early and seal-supply (m = 0).

## Design and measures

Frozen reference model, one-clock settings, histories 1311–1315, step 0.125, end 34.5, 64 cells,
controls only, 20 runs. Couplings on: moving cells, cavity as a pocket body, shell envelope, ligand
compartment, fates, pump capacity. GPU energy gradient on the GTX 1080 Ti, 4 workers, low priority.
Build check: history 1316 at step 0.5, no outcome printed.

The measures are those of sealed-outer-layer-v1, plus:

- the share of the cavity's faces that belong to inner cells at the end (count; area for new runs);
- steps where the contractility acted.

One-sided mass means at least 8 inner cells, side cosine ≤ −0.5 and depth ≥ 0.15. "In at least 4
of 5" applies unless stated.

## Forecasts

| | statement | p |
|---|---|---|
| C1 | all 20 runs complete and clean | 0.15 |
| C2 | sc2 (early): at least 15 inner cells at the end | 0.85 |
| C3 | sc2 (early): at least 3 inner cells not touching the cavity at the end | 0.40 |
| C4 | sc2 (early): cavity depth at the end ≥ 0.15 | 0.30 |
| C5 | sc2 (early): one-sided inner mass | 0.25 |
| C6 | sc3 (early): one-sided inner mass | 0.30 |
| C7 | sc15 (early): one-sided inner mass | 0.15 |
| C8 | sc2 (supply): one-sided inner mass | 0.35 |
| C9 | median depth at the end rises strictly with m (0, 0.5, 1, 2; early) | 0.45 |
| C10 | sc2 (early): cavity water at the end above the comparison | 0.60 |
| C11 | sc2 (early): inner share of the cavity's faces at the end below the comparison | 0.65 |
| C12 | sc2 (early): NANOG-high at the end within 3 of the comparison | 0.60 |
| C13 | at least one arm–clock pair gives a one-sided inner mass | 0.45 |

**Reasoning.**

- **Energy.** With the seal, the cheapest way for apolar cells to lose cavity contact is to stack
  behind outer cells, which then line the cavity. A cluster on the side where the inner layer is
  already thicker is the low-energy end.
- **Dynamics.** Getting there means cells sliding around the cavity under a guarded descent that
  already rejects many steps. The lining may therefore jam, so I keep one-sidedness under even odds.
- **Pumping.** If outer cells line more of the cavity, more water enters (C10, C11).
- **Timing.** The late clock started closest to the threshold (depth 0.11–0.13) (C8).
- **Fates** have not followed position (C12).
- **Solver load.** Stronger contractility raises the solver load (C1).

## Rules of the study

One run of each job; failures kept; no rescue; post hoc analysis labelled. Not blind: the design
follows directly from the two previous studies' outcomes, and the comparison runs are known. The
seal, radial divisions and contractility are imposed rules. A pass shows what this combination
does, not that the embryo uses it.
