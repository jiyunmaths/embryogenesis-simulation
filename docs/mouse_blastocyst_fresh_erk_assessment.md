# Frozen hybrid tested in two fresh zygote histories

**14 December 2026.** Histories 1401 and 1402 were registered before simulation, and each developed from a single zygote. The faster-clock control and live ERK arm share the full state at 32 cells and evolve with the same endogenous signaling, mechanics and hydraulics. All four branches pass the registered numerical checks and finish at 88 cells. The pinned source, registration and per-step dense ligand records are preserved. [Protocol](mouse_blastocyst_fresh_erk_protocol.md) · [Registration](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/mouse-blastocyst-fresh-erk-v1/registration.json)

## Marker balance and signaling

ERK accumulation meets the registered marker balance criterion in **one of two** fresh histories. It lowers NANOG-high in both and gives an inconsistent GATA6-high response. Model ICM membership is identical between arms at every scored frame, so the same-cell comparison gives the same fractions.

| History | Rule | NANOG-high | GATA6-high | Unresolved |
|---|---|---:|---:|---:|
| 1401 | Faster clock | 29.96% | 28.31% | 41.73% |
| 1401 | With ERK accumulation | 28.69% | 28.91% | 42.40% |
| 1402 | Faster clock | 24.08% | 19.77% | 56.16% |
| 1402 | With ERK accumulation | 19.83% | 19.01% | 61.17% |
| Equal-history mean | Faster clock | 27.02% | 24.04% | 48.94% |
| Equal-history mean | With ERK accumulation | 24.26% | 23.96% | 51.78% |

All values average the 28 frames in the 64–89-cell window. The mean stage GATA6-high change is +0.60 percentage points in 1401 and −0.76 in 1402. In each arm the ICM shows both high states at a share of at least 10% each for one model time unit. The first such window starts around 60 cells in 1401 and 72 in 1402. In every arm the first persistently GATA6-high ICM lineage retains its call through a sampled division. These are short marker-persistence tests under the continuing signaling environment.

Raw ligand varies across model ICM cells, with a frame-averaged standard deviation of log ligand around 0.010–0.013. Adding ERK barely changes that measure in either history. Anatomical coverage changes more than the ICM classifier membership. On each arm's own strictly inside cells, GATA6-high falls from 22.83% to 19.95% in 1401 and from 13.44% to 11.63% in 1402. The model retains its weak first-cleavage cue and seeded heterogeneity.

## Cavity and original inner-cell retention

Each branch maintains a dominant cavity throughout the final model time unit. At time 20 the cavity occupies all reported pooled water, with roughly 292 pL in each branch and its centroid 17–19% of an envelope radius from the center. The outer envelope remains nearly round, with an axis ratio around 1.0024. A dominant cavity and complete containment are separate outcomes.

| History | Fully inside at 64 cells, clock → ERK | Fully inside and connected at 88 cells | Inside descendants of the original 32-cell inner founders |
|---|---|---|---|
| 1401 | 16 → 15 | 22 → 18 | 20/22 → 16/22 |
| 1402 | 17 → 16 | 20 → 17 | 17/20 → 16/20 |

The 1401 clock and 1402 ERK arms have small sampled cavity exterior openings in the final time unit. All four have zero sampled exterior cavity area at the endpoint. Both 1401 arms register one earlier wet-lens crossing, while neither 1402 arm registers one. Numerical qualification covers the budget and geometry checks. Continuous containment remains open.

The matched runs test generalization through the same early window as the preceding study. They reproduce coexistence of the two marker profiles and cavity dominance. They do not reproduce the fixed-ligand GATA6-high gain across both new histories. The 128-cell stage, later inner-cell retention and mechanical timestep refinement are outside this test.

[Scored results](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/mouse-blastocyst-fresh-erk-v1/summary.json) · [Frozen source manifest](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/mouse-blastocyst-fresh-erk-v1/source_manifest.json)
