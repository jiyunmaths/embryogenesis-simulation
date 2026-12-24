# Prediction: the spectrum of the model's ligand reception kernel

Claude, 19 December 2026, about 20:05. Registered before any spectrum is computed. Desk work on a captured
network object; no change to the model or to any registered file.

## The question

The rates study found that at coupling-kernel eigenvalue mu = 0 the FGF4 column of the Jacobian vanishes, so
the model breaks symmetry cell-autonomously, and that the anti-phase mode (mu = -1) is *more* unstable
(+2.844) at a *lower* cliff (0.5580) than the differential mode. If the model's ligand field supported
anti-phase modes, lateral inhibition would be the faster route to a split. This asks whether it does.

## What is being computed

From a live network object captured during a frozen-configuration run at 32 and at 64 cells, the effective
reception kernel mapping per-cell secretion to per-cell read signal at the quasi-steady state of the
extracellular field:

    K = gain * Sense * A^-1 * Route * diag(secretion),
    A = diag(capacities*bulk_decay + uptake) + length_squared * Laplacian

normalised by its Perron root, so mu_1 = 1 is the uniform mode and mu_2..mu_n are the differential modes.
The cliff for each mode is taken from the frozen circuit's 3x3 mode Jacobian, as in the rates study.

## Predictions

| # | statement | p |
|---|---|---|
| K1 | At 32 and 64 cells the captured network has one extracellular site per cell with identity sensing and routing (no pocket routing before the cavity opens) | 0.70 |
| K2 | **Every eigenvalue of K is real and strictly positive: no anti-phase mode exists at any cell number** | 0.85 |
| K3 | Route = Sense-transpose, so K is similar to a symmetric positive-definite matrix by construction rather than by accident | 0.65 |
| K4 | The smallest differential eigenvalue mu_min is at or below 0.05, i.e. the field is in the well-mixed limit and the effective cliff is the mu = 0 value 0.6941 | 0.70 |
| K5 | The largest differential eigenvalue mu_2 is below 0.5 | 0.60 |
| K6 | mu_min falls between 32 and 64 cells (more well-mixed with more cells) | 0.60 |
| K7 | The slowest differential extracellular relaxation rate exceeds the circuit's escape rate (+1.222 per unit) by at least 10x | 0.60 |
| K8 | `gene_rate_scale` leaves every extracellular rate unchanged, so the separation in K7 widens by exactly 2.07x under the `slow` arm | 0.90 |

## Reading rule, fixed in advance

- **If K2 holds**, the lateral-inhibition line is **closed**, and closed structurally rather than by a parameter
  choice: no setting of conductance, capacity or decay can give the model a neighbour-to-neighbour anti-phase
  mode while sensing and routing are transposes of each other and the loss matrix is a positive diagonal plus a
  graph Laplacian. The next move is then not to tune exchange but to read the embryo's nearest-neighbour fate
  correlation and decide whether anti-phase coupling is needed at all.
- **If K2 fails** (some mu < 0), anti-phase modes exist and the question becomes how much weight they carry and
  why the observed cliff is still the mu = 0 value. That would make a 3D test of the coupling worth pricing.
- **If K4 fails** with mu_min well above 0, the model is not well-mixed and the observed 0.694 cliff needs
  another explanation; the section 5 reading of today's review would be wrong and is to be withdrawn.

K2 and K4 are the load-bearing items. K1, K3 and K8 are structural checks that make the others interpretable;
they are not evidence about the biology.
