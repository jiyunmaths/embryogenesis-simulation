# Coexpression and fate formation with dynamic FGF4

This CPU screen uses the existing Bessonnard–De Mot reconstruction in `reviews/2026-12-18-claude-circuit-screen/bess.py`. Run its five-variable circuit for GATA6, NANOG, receptor, ERK and locally produced FGF4 on the original periodic 5×5 grid. The recorded FGF4 is the evolving endogenous secretion–decay state. Each cell reads the mean current state of itself and its four neighbors, scaled by its declared sensitivity. For half dose, multiply the FGF4 production coefficient `vsf` by 0.5. Start every dose with the same ligand stock of 0.07. Hold marker kinetics and signal processing fixed within each comparison. The reconstruction uses local averaging for reception. It has no separate extracellular diffusion field, division, cavity or mechanics.

Use twenty new seeds (6101–6120), with the same draws in both doses of each comparison. Native initialization has NANOG and GATA6 at zero, receptor at 2.8 and ERK at 0.25. Compare:

| Panel | Signal gain and source of heterogeneity | Doses |
|---|---|---|
| Primary | Native gain 1, per-cell sensitivity drawn once from uniform ±10%, as in the reconstruction | Full, half, zero |
| Initial fluctuation | Gain 1, uniform sensitivity, one zero-mean FGF4 stock fluctuation of at most 0.1% relative | Full, half |
| Prior higher gain | Gain 1.5 from the earlier exploratory grid, with the primary panel's fixed sensitivities | Full, half |
| Symmetry control | Gain 1, uniform sensitivity and exactly equal initial states | Full, half, one deterministic repeat |

The higher-gain panel checks sensitivity to a previously scanned setting. Score it separately from the primary experiment. Use the original end time of 100 circuit units, with a declared extension to 200 to check delayed appearance or loss.

## Readouts and checks

Define double-positive by both markers exceeding 20% of their respective single-positive reference concentrations, taken from the stable limbs at fixed input 0.06 (NANOG 1.844183 and GATA6 1.887012). The fixed-input values define observation thresholds. No chemistries are clamped in the trajectories. Score the longest interval with at least 13 of 25 cells double-positive, and individual uninterrupted double-positive dwell times. Fifteen continuous circuit units of majority coexpression is a descriptive screening target. No experimentally validated conversion from these circuit units to embryo hours is available. Also report duration under 15% and 25% marker thresholds. Cells below both thresholds at initialization do not count.

For the endpoint require a positive marker together with the reconstruction's tenfold dominance rule. A history retains both profiles if at least two cells of each profile keep that label through the final five units. Report counts separately, both at t=100 and t=200, to distinguish loss of a profile from an unresolved state. Report PrE share relative to full dose and exposure in the previously identified stable clamped-input interval 0.05751–0.06628. Concentrations can be compared directly within this circuit. They are dimensionless.

Use LSODA for the full panel, with an independent Radau audit of seeds 6101 and 6102 in every arm and of both symmetry controls. Score every 0.1 circuit unit. Audit endpoint labels and double-positive durations on the nominated histories. Require complete time coverage, finite physical states, ERK in [0,1] to integration tolerance, and a checked ligand source–loss budget. Report audit discrepancies explicitly. Register these readouts and hash the runner and reused reconstruction before computing any new outcomes.
