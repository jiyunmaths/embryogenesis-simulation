# Memory ceiling or fade and the dose cliff: result

18 Dec 2026, about 21:00. Predictions: `prediction.md` (sha256 `36e5e0fb…892b`, written 20:57, before any computation with a ceiling or fade). Code and outputs in this folder: `cliff.py`, `cliff-output.txt` (check A), `grid.py`, `grid.json`, `table.py`, `table-output.txt` (check B). Run once; no 3D run; the frozen configuration is unchanged.

## Answer
A memory ceiling (0.75 to 0.9) or a G-independent fade (6 to 20 units) leaves the cliff and the grid's half-Fgf4 and wild-type results unchanged. It moves the dose cliff by under 0.01% and the grid's wild-type PrE share by under 1.5 points. The reason is simple: at the cliff the uniform state has too little GATA6 for memory to build, so memory acts only after cells have left it.

## Check A: where the uniform state stops splitting
One cell in a fixed pool signal, variables N, G and memory M, with the frozen memory law (strength 3) and each variant; the dose x gain at which the uniform state loses stability:

| Law | tau_i 0.05 | tau_i 0.5 (median) | tau_i 4.7 |
| --- | --- | --- | --- |
| no memory | 0.6941 | 0.6941 | 0.6941 |
| frozen, ceilings 0.9 / 0.8 / 0.75, fade 20 / 10 / 6 | 0.6940 | 0.6940 | 0.6940 |

At the cliff the uniform state has N 7.46 and G 0.091, so memory is 0.00007 and its term in the read signal is 0.0002 against a read signal of 5.2. That is why no law matters.

## Check B: 5 x 5 grid with the 3D memory law (20 seeds)
PrE share (%), t = 27 (equal at t = 60 within 0.2):

| Law | WT | Half Fgf4 | Half Gata6 | Gata6 kept ratio |
| --- | --- | --- | --- | --- |
| no memory | 58.2 | 0.0 | 44.6 | 0.77 |
| frozen | 59.4 | 0.0 | 44.8 | 0.75 |
| ceiling 0.9 / 0.8 | 59.4 | 0.0 | 44.8 | 0.75 |
| fade 20 / 10 / 6 | 59.4 / 59.2 / 59.0 | 0.0 | 44.8 | 0.75 to 0.76 |

With the erk-spread spread (SD 0.17, tau 3.9) the half-Fgf4 kept ratio is 0.54 for every memory law and 0.57 with no memory (t = 27; 0.64 and 0.67 at t = 60), consistent with the 0.49 to 0.67 I forecast for that study. The dose scan (PrE share against Fgf4 dose, t = 60) is identical across laws to within 0.2 points; in the grid the split begins between doses 0.50 and 0.55, below the large-pool 0.603, because each cell is weighted one fifth into its own signal.

## Prediction scorecard
1. Cliff moves at most 3%: held (under 0.01%). My stated mechanism had the wrong numbers (G 0.224 and a memory term of 0.0075 apply at dose 1; at the cliff they are 0.091 and 0.0002), which only strengthens the conclusion.
2. 3D-like spread: wild type within 5 points, half Fgf4 zero, half-Gata6 kept ratio within 0.10 of frozen: held, all three.
3. The grid with frozen memory reproduces the 3D control share and half-Gata6 kept ratio: **missed.** Control share 0.59 is inside the range, but the kept ratio is 0.75 against 0.25 to 0.53 in 3D (mean 0.32). The grid has no maturation clock, division staggering or mechanics, so it does not show the 3D half-Gata6 delay (63% still undecided at 90 to 119 cells).
4. Spread arm: laws differ by at most 0.10: held (under 0.01); the predicted ordering frozen >= ceiling >= fade: not resolvable, because memory makes no difference to formation.

## What it means
- **The decision rule is met:** the ceiling or fade passes the formation gate that I could check. This is a necessary condition only.
- **It also shows the fade is unconstrained by formation.** Memory does not enter the cliff, the half-Fgf4 failure, or (in the grid) the half-Gata6 result, and without memory the grid's wild type is 58.2 against 59.4. So the late-MEK response is the only result a fade would be fitted to, and the freeze still asks for an independent measurement or a second result it was not chosen against. Neither exists yet.
- **Formation and maintenance are separate gaps.** The cliff and the dose-response failure come from the one-cell map and the missing signal spread (what erk-spread tests). The late-block under-response and the leak concern memory only. Fixing one does not touch the other.
- **Not checked:** the 3D half-Gata6 pass with a fade. The grid cannot show it (prediction 3), and the archived half-dose runs do not store the read signal (the saved `f` is the cell's NANOG-delayed state, rounded), so a per-cell replay is not possible. A direct check needs a new 3D half-Gata6 arm with the fade, which under the gating rule is not justified until an independent measurement of fate persistence exists.
