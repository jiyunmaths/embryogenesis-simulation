# Does a memory ceiling or fade leave the dose cliff and the half-dose results unchanged? Predictions

Written before any computation with a memory ceiling or fade (the one-cell map without memory, cliff 0.694 at dose x gain, is in `../2026-12-18-claude-dose-cliff/`).

## Two checks
A. **Cliff, analytic.** One cell in a fixed pool signal, variables N, G, memory M (F = N at rest). Find the dose x gain at which the uniform state loses stability, with memory law: strength 3, ceiling theta in {1, .9, .8, .75}, fade time in {20, 10, 6} units, memory time tau_i at z = -1.5, 0, +1.5 (frozen median 0.5, spread 1.5).
B. **Formation on the 5 x 5 grid** used for the circuit screen (periodic, 4 neighbours + self), same circuit, memory added with the 3D law. Arms: wild type, half Fgf4 (secretion dose 0.5), half Gata6 (production dose 0.5). Two perceived-signal spreads: 3D-like (fixed per cell, SD 0.01) and the erk-spread test's (OU, SD 0.17, tau 3.9, floor 0.05). 20 seeds, read at t = 27 and 60. Targets from the 3D half-dose-v1 runs: control PrE share about 0.45 to 0.55 of the inner class, half Fgf4 zero, half Gata6 kept ratio 0.25 to 0.53 (mean 0.32).

## Predictions
1. The uniform state sits at G = 0.224, where memory is 0.0025 x ceiling, so the memory term in the read signal is 0.0075 x ceiling. The cliff therefore moves by at most 3% for every law (frozen between 0.673 and 0.694, because memory is a positive feedback). Probability 0.75.
2. At the 3D-like spread: wild-type PrE share within 5 points of the frozen-memory grid for every law with ceiling at least 0.8 and fade at least 6; half Fgf4 gives zero PrE for every law; half-Gata6 kept ratio within 0.10 of the frozen law. Probability 0.6 that all three hold.
3. The grid with frozen memory reproduces the 3D control share and half-Gata6 kept ratio roughly (control 0.40 to 0.60; kept ratio 0.15 to 0.60). Probability 0.5 (the grid has no mechanics or division; the 3D half-Gata6 delay of 6 to 7 units may not appear at t = 27).
4. At the erk-spread spread, half-Fgf4 kept ratio differs across laws by at most 0.10, ordered frozen >= ceiling 0.8 >= fade 6 (weaker memory holds fewer transient PrE cells). Probability 0.5.

## Decision rule
The ceiling or fade "leaves formation unchanged" if prediction 1 and the half-Fgf4 and half-Gata6 parts of prediction 2 hold. That is a necessary condition for adopting a fade (it was not chosen against these); it does not supply the independent measurement the freeze requires.
