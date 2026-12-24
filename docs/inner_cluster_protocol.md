# Inner cluster: protocol (inner-cluster-v1)

Written 11 December 2026 before any outcome. Runner `benchmarks/inner_cluster.py`, verifier
`reviews/2026-12-11-claude-inner-cluster-verify.py`, tests `tests/test_inner_cluster_study.py`.

## Question and diagnosis

inner-mass-retention-v1: with radial divisions there are 10–13 inner cells at 32 cells, and when the
cavity opens at 32 cells no position-keyed tension keeps 8 of them. Reading three of its runs after
scoring (post hoc, used here only for design):
- the cavity body starts near the surface (depth 0.57–0.60) and reaches the centre (depth < 0.1)
  within about three time units, by about 70 pL;
- at every time almost every inner cell touches the cavity: the inner cells form a lining layer
  between cavity and outer cells, not a cluster;
- as the cavity grows the lining layer is squeezed out to the surface. Doubling the cavity-face
  tension of outer cells slows this because it makes outer cells avoid the cavity, so the inner
  cells line it.

In the blastocyst the opposite holds: outer (trophectoderm) cells line most of the cavity and the
inner cells sit as one cluster on one side. Inner cells are more contractile than outer ones
(Maître et al. 2016 measured about 1.5 times the surface tension). This study asks whether
contractile apolar cells, made inner by radial divisions, cluster away from the cavity during the
first expansion, keep their number, and leave the cavity off-centre.

## Rules

Every arm: radial divisions at the 8-to-16 and 16-to-32 rounds (β = 1000), unequal polarity
inheritance (an inner daughter starts with polarity near 0), apolar surface tension
×(1 + k(1 − polarity)) — the radial_polar arm of oriented-division-v1. With a = 1 − polarity, two
new state-keyed rules act once a cavity body exists (from about t = 9.4, the first expansion):

- cavity faces: tension × (1 + m a) — apolar cells are contractile on the cavity as on the surface;
- faces between two cells: tension × (1 − c aᵢ aⱼ) — apolar cells adhere to each other.

| arm | k (surface) | m (cavity) | c | clock |
|---|---|---|---|---|
| base | 0.725 | 0 | 0 | early (must equal oriented-division-v1 radial_polar-early) |
| free15 | 0.725 | 0.725 | 0 | early (ratio 1.5) |
| free3 | 2 | 2 | 0 | early (ratio 3) |
| free3_coh | 2 | 2 | 0.5 | early and supply |
| free5_coh | 4 | 4 | 0.5 | early (ratio 5) |

The rules are applied in a runner subclass by handing the model's own relaxation step the changed
tension matrix; no model file is edited. A test shows the base arm equals the radial_polar model and
that the rules act only once a body exists. The ratios 3 and 5 are beyond the measured 1.5; they ask
whether any strength works.

## Design and measures

Frozen reference model, one-clock settings, histories 1311–1315, step 0.125, end 34.5, 64 cells,
controls only, 30 runs. Couplings on: moving cells, cavity as a pocket body, shell envelope, ligand
compartment, fates. GPU energy gradient on the GTX 1080 Ti, 4 workers, low priority.

Measures as in inner-mass-retention-v1, plus inner cells touching the cavity at the end (lining).
One-sided mass = at least 8 inner cells, side cosine ≤ −0.5, cavity depth ≥ 0.15. "In at least 4
of 5" unless stated.

## Forecasts

| | statement | p |
|---|---|---|
| C1 | all 30 runs complete and clean | 0.25 |
| C2 | base equals oriented-division-v1 radial_polar-early cell for cell at the end, 5 of 5 | 0.85 |
| C3 | free3 (early): at least 8 inner cells at t = 18.625 | 0.45 |
| C4 | free3 (early): at least 8 inner cells at the end | 0.35 |
| C5 | free15 (early): at least 8 inner cells at t = 18.625 | 0.40 |
| C6 | free3_coh (early): at least 8 inner cells at the end | 0.30 |
| C7 | free3_coh (early): one-sided inner mass | 0.20 |
| C8 | free5_coh (early): at least 8 inner cells at the end | 0.25 |
| C9 | free5_coh (early): cavity depth at the end ≥ 0.15 | 0.30 |
| C10 | free3_coh (supply): at least 12 inner cells at the end | 0.70 |
| C11 | free3_coh (early): NANOG-high at the end within 3 of base | 0.55 |
| C12 | no arm–clock pair gives a one-sided inner mass | 0.60 |

Reasoning. Making apolar cells costly on the cavity removes the lining layer's reason to stay
inside, so the inner cells either cluster (retention) or are pushed out (loss); I cannot tell which.
A strong rule may also make the solver reject steps (C1). The late clock kept about 12 with doubled
outer-face tension and should keep at least as many here (C10). Fates have not followed position
before; with inner cells no longer exchanging ligand through the cavity they might (C11).

## Rules of the study

One run of each job; failures kept; no rescue; post hoc analysis labelled. Not blind: the diagnosis
above comes from runs of the last study, and the base arm repeats known runs.
