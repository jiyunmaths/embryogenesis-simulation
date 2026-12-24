# Sealed outer layer: protocol (sealed-outer-layer-v1)

Drafted, built and registered 11 December 2026 before any outcome. Runner
`benchmarks/sealed_outer_layer.py`; tests `tests/test_sealed_outer_layer_study.py`; independent verifier
`reviews/2026-12-11-claude-sealed-outer-layer-verify.py` (written before outcomes).

## Question

In the last three studies, inner cells made by radial divisions (8–12 at 32 cells) were lost during
the first cavity expansion. Each was lost by gaining a face on the embryo surface. No tension rule
stopped this, whether keyed to position or to state (inner-mass-retention-v1, inner-cluster-v1).
An exploratory trace (`reviews/2026-12-11-claude-cavity-centring-trace.md`) showed that the tension
balance centres the cavity, not the model's guard that keeps the cavity off the surface. Where water
enters cannot move the cavity, because a body has one pressure and one pump share.

In embryos the outer cells form a sealed epithelium from about 16–32 cells, and inner cells do not
re-enter it. This study imposes that seal and asks what follows. Does the inner mass, once it cannot
leave, sit on one side and push the cavity off-centre? Or does it stay a lining layer around a
central cavity?

## Rule

Once a cavity body exists (about t = 9.4 on the early clock, about t = 18 on the supply clock),
a cell with no surface face is sealed, together with all its descendants. In each relaxation step:

1. A sealed cell found on the surface (for example after the tissue is carried with the growing
   envelope, or after a division) is moved towards the centre, its site ×0.97, at most 30 times.
   This is how the model treats a cavity body on the surface.
2. A descent candidate that gives a sealed cell more surface face than at the step's start (or any,
   if it had none) is rejected, as the model rejects a body on the surface.

Outer cells may still become inner (and are then sealed). With no sealed cell the step is the
model's own. The rule is applied in a runner subclass by wrapping `pocket_body.relax_enclosed` for
the step; no model file is edited. A test shows that the arm without the seal equals the
radial_polar model exactly.

| arm | divisions | inheritance, apolar surface tension | apolar cohesion c | clock |
|---|---|---|---|---|
| seal | radial (8→16, 16→32) | yes, k = 0.725 | 0 | early and supply |
| seal_coh | radial | yes, k = 0.725 | 0.5 | early |
| seal_plain | model (long axis) | yes, k = 0.725 | 0 | early |

Cohesion is the cell–cell rule of inner-cluster-v1: faces between cells × (1 − c aᵢ aⱼ), with
a = 1 − polarity.

Comparison runs (pinned, not rerun): inner-cluster-v1 base-early, the same rules without the seal,
which equal oriented-division-v1 radial_polar-early. For the supply clock,
oriented-division-v1 radial_polar-supply.

## Design and measures

Frozen reference model, one-clock settings, histories 1311–1315, step 0.125, end 34.5, 64 cells,
controls only, 20 runs. Couplings on: moving cells, cavity as a pocket body, shell envelope, ligand
compartment, fates. GPU energy gradient on the GTX 1080 Ti, 4 workers, low priority.

The measures are those of inner-cluster-v1. In addition the study records:

- steps where the seal acted, nudges and seal rejections;
- steps ending with a sealed cell still on the surface ("breaches"), and the most such cells at once;
- sealed cells at the end.

One-sided mass means at least 8 inner cells, side cosine ≤ −0.5 and cavity depth ≥ 0.15. "In at
least 4 of 5" applies unless stated.

## Forecasts

| | statement | p |
|---|---|---|
| S1 | all 20 runs complete and clean | 0.30 |
| S2 | seal (early): at least 8 inner cells at the end | 0.80 |
| S3 | seal (early): cavity depth at the end ≥ 0.15 | 0.35 |
| S4 | seal (early): one-sided inner mass | 0.30 |
| S5 | seal_coh (early): one-sided inner mass | 0.35 |
| S6 | seal (supply): one-sided inner mass | 0.30 |
| S7 | seal (early): side cosine at the end ≤ −0.5 | 0.70 |
| S8 | seal (early): cavity water at the end within 10% of the comparison | 0.65 |
| S9 | seal (early): NANOG-high at the end within 3 of the comparison | 0.55 |
| S10 | seal_plain (early): at least 8 inner cells at the end | 0.30 |
| S11 | seal (early): the inner cells at the end include a NANOG-high and a GATA6-high cell | 0.55 |
| S12 | seal (early): at least 3 inner cells at the end do not touch the cavity | 0.40 |
| S13 | at least one arm–clock pair gives a one-sided inner mass | 0.45 |

Reasoning:

- **S2 checks the guard** more than it tests biology. It fails only if the seal leaks, or if inner
  cells are lost another way.
- **Position.** The real question is S3, S4 and S12: does a kept mass of 8–12 cells sit on one
  side, or line a central cavity? The trace showed that the tension balance centres the cavity
  around whatever tissue surrounds it. A lining layer of 10 cells around a central cavity is
  geometrically possible, so I give one-sidedness under even odds.
- **Side.** When inner cells remained before, they lay opposite the small offset (S7).
- **Water** is pump-limited, so it should not change (S8).
- **Fates.** They have followed ligand exchange, not position (S9). Inner cells were mixed when
  kept (S11).
- **seal_plain** starts with 3–5 inner cells at 32 cells and gains only by internalisation (S10).
- **Solver load.** The guard may make the solver reject many steps and leave the cavity touching
  the surface more often (S1).

## Rules of the study

One run of each job; failures kept; no rescue; post hoc analysis labelled. Not blind: the diagnosis
comes from runs of the last two studies, and the comparison runs are known. The seal is imposed,
not derived from junction mechanics. A pass shows what a seal would do, not that the embryo has
this mechanism.
