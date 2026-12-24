# Prediction: can a circuit keep a progenitor stage under the measured spread?

Claude, 19 December 2026. Written and hashed BEFORE any outcome was computed. Desk work: one-cell maps and
5x5 grids, no 3D run, no change to the model or to any registered file.

## Why

The `erk-spread-v1` audit (19 Dec) found that a measured 17% spread on the read gain destroys the model's
coexpressing progenitor stage: at 48 cells every frozen-control ICM cell is coexpressing, while every spread
cell is already at an extreme attractor. The 18 December screen found that the published tristable circuit
(Bessonnard 2014 / De Mot 2016), which does have a coexpression state, gives no primitive endoderm at half
Fgf4. Neither tested the two together. Question: does any circuit keep a progenitor stage that resolves
progressively AND give a graded half-dose response, under the measured 17% spread?

## What is tested

**Circuits** (structure only; no constant is chosen against an outcome):
- **A, frozen**: `embryo/regulation.py`. N' = a/(1+(S G/K^2)^2) - N, G' = (dose_G S/(1+N^2) - G)/tg, F' = (N-F)/tf.
- **B, Bessonnard/De Mot**: the rebuild pinned in `reviews/2026-12-18-claude-circuit-screen/bess.py`, unchanged.
- **C, soft frozen**: circuit A with both mutual-inhibition Hill exponents changed from 2 to 1. No new constant.

**Noise**: per-cell multiplier on the read gain. Two kinds at the same SD 0.17 (the measured ERK spread):
*fixed* (drawn once per cell, the 18 December screen's kind) and *OU* (correlation time 3.9, the kind
`erk-spread-v1` used). Grid 5x5 periodic, 20 seeds, doses 1.0, 0.5 and 0.0 of Fgf4 secretion.

**Classes**: each circuit's own rule (frozen: the label rule with its own uniform state and x_m; Bessonnard:
Tosenberger 2017's 10x rule). "Unresolved" = neither EPI nor PrE, the analogue of the embryo's double-positive
class. Also reported: coexpressing = both markers at or above 20% of their own high-state values.

**Embryo criteria** (five; from Saiz 2016 for the DP stage, Kang 2013 for the dose, Simon 2020 for the AUC):
1. **Progenitor stage**: unresolved reaches 0.50 or more at some time, and is below 0.25 at the end.
2. **Half dose**: kept (half-dose PrE / wild-type PrE) in 0.40-0.60.
3. **Wild type**: PrE fraction in 0.40-0.60.
4. **Looseness**: AUC of the early spread value against the end label in 0.57-0.76.
5. **Null**: zero Fgf4 gives zero PrE.

## Forecasts

| # | Statement | Forecast |
|---|---|---|
| Q1 | Frozen circuit: at wild-type dose the coexpressing state is NOT a stable steady state (it is a slow passage, so the stage is a timing device and not an attractor) | 0.85 |
| Q2 | Frozen circuit: the escape time from the coexpressing state falls by a factor of 3 or more when the 17% OU spread is added | 0.80 |
| Q3 | Bessonnard circuit: the coexpressing state IS a stable steady state at wild-type parameters (a real attractor) | 0.80 |
| Q4 | Bessonnard circuit under 17% OU spread: unresolved still reaches 0.50 or more (criterion 1's first half holds) | 0.55 |
| Q5 | Bessonnard circuit under 17% OU spread: kept at half Fgf4 is below 0.25 (the 18 December cliff survives the new noise kind) | 0.70 |
| Q6 | No circuit passes all five criteria | 0.80 |
| Q7 | Noise kind matters for the frozen circuit: kept(fixed 17%) and kept(OU 17%) differ by more than 0.10 | 0.45 |
| Q8 | At least one circuit passes four of the five criteria | 0.30 |
| Q9 | Soft frozen (C) has a wider band of read gains over which the coexpressing state persists than frozen (A) | 0.70 |

## Reading rule (set now)

A circuit is a candidate worth a 3D test only if it passes criteria 1, 2 and 3. Nothing here is adopted into
the frozen configuration: under the freeze a new setting needs an independent measurement or must explain two
results it was not chosen against. This screen is exploratory and is labelled as such.

## Discipline

Runs once. Failures are kept. Outcomes are read only after this file is hashed.
