# Memory reversibility, cheap per-cell test: predictions written before any block replay

18 Dec 2026, about 19:50. Only the validation (`validate-output.txt`, native input) has been run; no MEK-block or variant-law replay exists yet.

## Question
How reversible must commitment memory be for the model to lose about 13.7 points of PrE share under late MEK block (the embryo figure), without the memory changing what the control and the late-half-dose runs already do?

## Setup (fixed here)
Per-cell replay of the frozen circuit from the archived t = 21.5 states of histories 1501–1505, divisions and geometry held at the archived frames to t = 27, last frame held to t = 34. Block = gain 0, so the cell reads only strength x memory. Memory law: dM/dt = (ceiling x G^4/(1+G^4) - M)/tau_i - M/fade, tau_i the cell's own memory time (frozen, median 0.5 units, log-normal spread 1.5). Frozen: strength 3, ceiling 1, no fade. One unit = 1.6 h.
Grid: strength {3, 2.6, 2.4, 2.3, 2.2, 2.1, 2.0}; ceiling {1, .9, .8, .75, .7, .65, .6}; fade time {1, 2, 3, 4, 6, 10, 20} units. One law changed at a time.
Metric: share of the 21.5 GATA6-high ICM-class families with any non-GATA6-high descendant at the end ("PrE-family loss"), pooled over the five histories; also PrE share of ICM-class cells at t = 27 against the archived control. Embryo target: PrE share 0.593 -> 0.460, a 22% relative loss (3 litters); accept 15–30%.

## Predictions
1. Frozen law under block: loses at most 9 of about 71 families (the 9 with memory < 0.696 at 21.5), most likely 0–4 (0–6%), because memory rebuilds within about a unit while GATA6 stays high. Probability 0.7 that pooled loss at t = 34 is under 6%.
2. Strength alone and ceiling alone are step functions: no loss until strength x plateau memory (or 3 x ceiling) falls under the fold S = 2.09, i.e. ceiling under 0.70, then nearly all families lost (over 80%). Neither gives a loss in 15–30% except at a knife edge. Probability 0.8.
3. A memory-independent fade is graded, because the fade time acts through the spread of tau_i: a cell keeps its lock if tau_i/fade < 0.44. Predicted loss 22% at fade near 3.6 units (5.8 h), 15–30% for fade 2.5–6 at t = 34; at t = 27 about half as much. Probability 0.6 that at least one grid fade time gives 15–30% at t = 34.
4. Control and late-half-dose input: no variant on the grid loses more than 3% of tagged families by t = 27, because 1.15 x raw FGF4 alone exceeds the fold. Probability 0.8.
5. Any law that reaches 15–30% is a fade law, so the finding is that the memory's fade/leak, not its speed, is the quantity the late MEK response constrains. Whether such a value is independent of the late MEK data is a separate question (it is not: it would be fitted to it).

## What would count
A fade time in 15–30% passes this gate only as necessary: it still has to reproduce half-Fgf4 failure and half-Gata6 pass at formation (not replayable from archived late frames), and under the freeze needs an independent measurement or must also explain a second result it was not chosen against.
