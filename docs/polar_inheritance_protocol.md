# Making inner cells at division: protocol (polar-inheritance-v1)

Claude, 10 December 2026. Requested by the user ("Yes, build it"), following inner-cells-v1.

## Question

inner-cells-v1 found that a tension difference keeps the inner cells the model has but makes none, and that with
the cavity opening at 32 cells there are never more than 8. Embryos make inner cells at division: the polarised
(apical) surface goes unequally to the two daughters, and cells without it pull harder on their free surface and
sink inward (Maître et al. 2016; Korotkevich et al. 2017). Does that rule give the model about ten inner cells at
32 cells, keep them through cavity growth, and put the cavity to one side of them?

## Mechanism

Two changes, both in a subclass of the model inside the study's runner (`PolarCavity` in
`benchmarks/polar_inheritance.py`). No model file is edited, because another session's running study has them
hashed. With both off the subclass reproduces the model exactly (tested, and arm `none` below).

- **inherit:** at division the daughters share the mother's polarity in proportion to their faces on the embryo
  surface: pol = min(1, 2 × mother's polarity × own share). Equal faces give both the mother's value; a daughter
  with no face starts apolar. Daughters of an inner mother keep hers.
- **tension:** a cell's surface-face tension is multiplied by 1 + k(1 − pol). At k = 0.725 an apolar cell's face
  costs 1.5 times a polarised cell's, the measured ratio; k = 1.5 gives 2.17.

Unchanged: the model's own polarity rule (a cell with a surface face polarises at up to 0.85 per time unit, an
inner cell depolarises at 0.8), cell–cell and cavity-face tensions, and the outer-junction seal, which is a
weakest-pair measure of polarity among neighbouring outer cells and gates pumping and ligand exchange.

## Arms (30 runs, 64 cells, histories 1311–1315, step 0.125, end 34.5)

| Arm | inherit | k | Clock |
|---|---|---|---|
| none | no | 0 | early (pump on at 32 cells) |
| inherit | yes | 0 | early |
| tension | no | 0.725 | early |
| both | yes | 0.725 | early, and supply (pump on at t = 18) |
| strong | yes | 1.5 | early |

Couplings on: moving cells, pocket-body cavity, shell envelope, ligand compartment, pump capacity, fates with the
reference fate-to-mechanics coupling. GPU: GTX 1080 Ti, 4 workers, low priority.

## Measures

Inner cells at t = 9.125 (32 cells, when the early pump starts), 12.125, 18.625, 28.125 and the end; apolar cells
(polarity < 0.5), inner and outer; unequal divisions (smaller surface share < 0.25 of a polarised mother); time
the cavity opens; NANOG-high count and water at the end; cavity depth, side cosine and tissue thickness as in
inner-cells-v1. "One-sided inner mass" as there: at least 8 inner cells, cosine ≤ −0.5, depth ≥ 0.15.

## Forecasts

| | Forecast | p |
|---|---|---|
| Q1 | All 30 runs complete and clean | 0.50 |
| Q2 | none: end labels and inner flags equal the pump-capacity-v1 early control, cell for cell, in all five | 0.85 |
| Q3 | inherit alone: inner cells at 64 cells within 2 of none in at least 4 of 5 | 0.60 |
| Q4 | tension alone: at least 8 inner cells at 32 cells in at least 4 of 5 | 0.20 |
| Q5 | both: at least 8 inner cells at 32 cells in at least 4 of 5 | 0.35 |
| Q6 | strong: at least 8 inner cells at 32 cells in at least 4 of 5 | 0.45 |
| Q7 | both: at least 8 inner cells at the end in at least 4 of 5 | 0.25 |
| Q8 | strong: at least 8 inner cells at the end in at least 4 of 5 | 0.35 |
| Q9 | No arm–clock pair gives a one-sided inner mass in at least 4 of 5 | 0.60 |
| Q10 | both: the cavity opens by t = 12 in all five | 0.75 |
| Q11 | both: NANOG-high count at the end within 3 of none in at least 4 of 5 | 0.55 |
| Q12 | both, supply clock: at least 12 inner cells at the end in at least 4 of 5 | 0.35 |

Reasons. The embryo surface has a fixed area, so cells with dearer surface faces lose them to cells with cheaper
ones; that is the route by which an apolar cell sinks. It is a race against repolarisation, which in the model
takes about one time unit for any cell with a sizeable face, and I do not know which is faster (Q5, Q6 below
one half). Without inheritance all surface cells polarise together and little differs between them (Q4). Without
the tension term apolar daughters have a slightly cheaper face than polarised ones in the model (1.00 against
1.15), so inheritance alone should do little (Q3). Once inside, a cell depolarises and stays expensive to
re-expose, so cells made should be better kept than in inner-cells-v1, but the cavity still thins the shell
(Q7, Q8, Q12). Nothing pushes the cavity to one side (Q9). Apolar cells on the surface weaken the seal, which
may delay the cavity (Q10) and ligand exchange (Q11). My forecasts in inner-cells-v1 scored worse than even,
so these probabilities deserve little weight.

No outcome pilot. The coarse build check (history 1316, step 0.5, all six pairs) prints no outcome. Scoring:
Brier over the twelve. Independent verifier `reviews/2026-12-10-claude-polar-inheritance-verify.py`, written
before any outcome. The study runs once.

## Limits known in advance

The inheritance rule uses surface share after the split, not the position of a modelled apical domain; division
orientation is the model's (long axis of the cell). The tension term acts only on the embryo-surface face, not on
cavity faces or contacts. Repolarisation and depolarisation rates are the model's and are not calibrated. The
subclass is not part of the model; if an arm works it would be ported as an off-by-default option and retested.
The envelope has a fixed shape. 64 cells only.
