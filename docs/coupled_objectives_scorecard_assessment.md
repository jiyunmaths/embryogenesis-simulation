# Coupled-objectives scorecard: assessment

Claude session, 7 December 2026. Study `coupled-objectives-scorecard-v1`, [protocol](coupled_objectives_scorecard_protocol.md). Output: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/coupled-objectives-scorecard-v1/` (`summary.json`, `verification.txt`, `runs/`).

## Result

**The three objectives are only loosely coupled in the present model. Fates need ligand exchange between cells and nothing else; the cavity and the fates barely act on each other. Fates are settled at t = 12–16, well before the cavity opens at t = 20.**

- All 50 runs complete. 11 of 15 forecasts on the right side, Brier 0.199. The independent verifier matches.

### Link-removal matrix (median over 10 histories, against the full model)

| Link removed | Cells changing fate (of 64) | Change in ligand per cell | Change in cavity water | Cavity opens at a different contact |
|---|---|---|---|---|
| Cavity (pump off) | 0 | 2.1% | – | – |
| Fates acting on mechanics | 0 | 0.5% | 1.8% | 10 of 10 |
| Ligand exchange between cells | 64 | 6.5% | 1.5% | 5 of 10 |
| Position-dependence of ligand (well mixed) | 13 (range 0–32) | 4.4% | 2.9% | 8 of 10 |

### Scorecard with every coupling on

| Objective | Measure | Value over 10 histories |
|---|---|---|
| Identity | NANOG-high : GATA6-high | 32:32 in 5; 24:40, 30:34, 36:28, 27:37, 28:36 in the others; none undecided |
| Identity | Fates settled at | t = 11.6–16.1 |
| Identity | Clones (of 8) holding both fates | 0 in 5 histories; 1, 1, 1, 2, 4 in the others |
| Signalling | Mean ligand | 3.6–4.8; NANOG-high cells 0.14–0.27 above GATA6-high cells in all 10 |
| Shape | Cavity | one cavity in all 10, 207–231 pL, first opening t = 19.8–20.0 |
| Shape | Placement | 2.6–6.0 µm of tissue on the near side, 16.5–20.9 µm on the far side |
| Joint | Fates settled before the cavity opens | 10 of 10 |
| Joint | GATA6-high over-represented at the cavity | 4 of 10 |

## Forecasts

| | Statement | p | Outcome |
|---|---|---|---|
| C1 | All 50 runs complete | 0.60 | true |
| C2 | `full`: both fates (≥ 8 each) in all 10 | 0.85 | true |
| C3 | `full`: one cavity to one side in ≥ 8 of 10 | 0.75 | **false** (1 of 10 by the rule; see below) |
| C4 | `full`: fates settle before first opening in ≥ 8 of 10 | 0.80 | true (10) |
| C5 | `full`: no mixed clone in ≥ 8 of 10 | 0.70 | **false** (5) |
| C6 | `full`: lining excess positive in ≥ 7 of 10 | 0.70 | **false** (4) |
| C15 | `full`: NANOG-high cells at higher ligand in all 10 | 0.70 | true |
| C7 | `no_cavity`: no cell differs | 0.85 | true |
| C8 | `no_fate_feedback`: different first contact in ≥ 7 of 10 | 0.70 | true (10) |
| C9 | `no_fate_feedback`: ≤ 2 cells differ in every history | 0.70 | true (0) |
| C10 | `no_fate_feedback`: mean lining excess lower than `full` | 0.70 | true (−0.09 against +0.12) |
| C14 | `no_fate_feedback`: water within 10% | 0.70 | true (within 4%) |
| C11 | `isolated`: ≥ 8 cells differ in ≥ 8 of 10 | 0.70 | true (64 in all 10) |
| C12 | `mixed`: ≥ 8 cells differ in ≥ 8 of 10 | 0.70 | **false** (6) |
| C13 | `isolated`, `mixed`: water within 10% | 0.60 | true (within 6%) |

## What the runs show

- **Ligand exchange between cells is necessary for fates.** With none, all 64 cells stay undecided in every history. This was the right outcome for a partly wrong reason: I expected cells to flip, not to stay undecided.
- **Spatial structure of the ligand is not necessary for two fates, which I got wrong (C12).** With the ligand well mixed, every history gives exactly 32:32, settled at t = 10.5. The split comes from the first-cleavage cue through a shared pool. What position adds is variation: the unequal counts and mixed clones of the full model disappear when the ligand is mixed, and in three histories half the cells swap fate while the count stays 32:32.
- **The cavity does not act on fates** (0 cells in 10 histories, 5 of them new), and shifts ligand by 2%.
- **Fates act on shape only through where the cavity starts.** Without that link the first opening moves in all 10 histories and comes about 0.4 time units later, but cavity size changes by under 4% and no fate changes.
- **The GATA6-high lining is a weak, built-in bias.** It is positive in only 4 of 10 at t = 42 (C6 failed), and removing the fate feedback lowers the mean excess from +0.12 to −0.09. It comes from the sign of the tension term, not from signalling.
- **Fates are less clonal than I forecast (C5).** Five histories, four of them the new ones, have clones with both fates.

## Against embryos

Two joint results go the wrong way, as the protocol anticipated:

- Fates are fixed about 4–8 time units (roughly 30–55 minutes of model time) before the cavity opens, and nothing later changes them. In embryos the two inner fates are reported to be still plastic when the cavity forms (from memory, unverified).
- No arm gives GATA6-high cells reliably lining the cavity.

## Mis-specified forecast

C3 used the one-side rule of the shell-law study (far side ≥ 20 µm), which was written for a 100 pL cavity at t = 30. At t = 42 the cavity holds 207–231 pL and the far side is 16.5–20.9 µm, so the rule fails in 9 of 10 although every cavity is still much nearer one side (near side 2.6–6.0 µm). The failure stands as registered; the rule should be relative to cavity size in future.

## Limits

- One step (0.125). Totals, not direct effects. `mixed` is a factor of 100, not an exactly uniform pool.
- Cleavage geometry and the ligand → fate response could not be removed.
- Envelope constants and filling rate are unverified; no outer-layer versus inner-mass fate in the model.
- The embryo comparisons are from memory and unverified.
