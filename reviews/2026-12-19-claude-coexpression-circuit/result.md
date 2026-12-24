# Result: can a circuit keep a progenitor stage under the measured spread?

Claude, 19 December 2026, about 09:40. Desk work: one-cell maps and 5×5 grids, no 3D run, no change to the model
or to any registered file. Prediction registered at 08:56:38 and hashed
(`prediction.sha256`, sha256 `116d3689…556e`) before any outcome was computed.

**Score: 7 of 9 items true, Brier 0.280.** The two misses (Q3, Q6) were both confident and wrong, and both
changed the picture.

## 1. Bottom line

1. **Neither circuit has a stable coexpressing state.** In the frozen circuit and in the published
   Bessonnard/De Mot circuit alike, the coexpressing state is a transient, not an attractor. The repair the
   question assumed — "make the double-positive state stable" — is not available in either. This refutes the
   premise of my own `erk-spread-v1` audit and of the 18 December note's reading of Bessonnard.
2. **What separates the two circuits is escape rate, not stability.** The frozen circuit leaves its coexpressing
   state with a rate of +1.22 per unit at its operating point; its progenitor stage lasts **2 units** under the
   measured spread. The embryo's double-positive stage lasts about **15 units** (32 to about 120 cells, roughly
   24 h at 1.6 h per unit). The model's stage is about **7× too short**.
3. **No operating point fixes it.** The stage is 1.5–2.5 units at every gain from 0.70 to 1.50. With a 17% spread
   and the cliff at 0.694, a cell cannot sit near the cliff: at gain 0.70 about half the cells are above it at any
   moment. **The spread, not the mean gain, sets the stage duration.**
4. **Softening the switch destroys the split.** With both mutual-inhibition exponents at 1, the symmetry-breaking
   mode is stable at every gain, so cells never resolve (50–75% still unresolved at the end). Exponent 2 is what
   makes the model break symmetry at all.
5. **The kind of noise is what sets the signal-to-fate looseness.** A fluctuating (OU) spread gives AUC 0.645–0.752,
   inside the embryo's 0.57–0.76. A fixed per-cell spread of the same size gives 0.796–0.86, and 0.96–1.00 for the
   soft circuit: fate becomes almost perfectly predictable from the noise value. The 18 December screen used fixed
   spreads throughout.

## 2. Part 1: the one-cell maps

Files: `onecell.py` / `onecell-external-output.txt` (signal held external — a different question, kept),
`onecell2.py` / `onecell2-output.txt` (self-consistent), `onecell3.py` / `onecell3-output.txt` (by mode).

The uniform coexpressing state is **stable against uniform perturbations at every dose** (eigenvalue −1.03 to
−2.06). What goes unstable is the **differential mode**, in which cells diverge from one another. Computed that
way, the frozen circuit's coexpressing state loses stability at gain × dose = **0.6941**, which reproduces the
project's 0.694 cliff exactly and confirms the decomposition.

| gain × dose | uniform mode | differential mode | escape from 0.3% | escape from 17% |
| --- | --- | --- | --- | --- |
| 0.500 | −1.03 | −0.64 | stable | stable |
| 0.694 | −1.09 | −0.0004 | stable | stable |
| 0.800 | −1.15 | +0.398 | 12.9 units | 2.7 units |
| 1.000 | −1.35 | +0.990 | 5.2 | 1.1 |
| **1.150** (the frozen gain) | −1.62 | **+1.222** | **4.2** | **0.88** |

This is the quantitative explanation of yesterday's audit: the measured spread cuts the escape time from 4.2 to
0.9 units, a factor of 4.8 (**Q2 true**). It matches what the 3D runs show — the frozen control resolves over
about 7 units from t 9, the spread runs within about 1.5.

The Bessonnard circuit at its published input has exactly three steady states: PrE and EPI, both stable
(eigenvalue −0.077, a time constant of 13 units), and a coexpressing state that is a **saddle** (+0.631). Away
from that input the coexpressing state does not exist at all. So **Q3 is false**: its 96% coexpression at t = 10
in the 18 December screen is a long transient, long because every rate in that circuit is slow, not because the
state is stable.

## 3. Part 2: the grids

Files: `grid.py` / `grid-output.txt` / `grid.json` (frozen and soft), `bgrid.py` / `bgrid-output.txt` /
`bgrid.json` (Bessonnard), `score.py` / `score-output.txt`. 5×5 periodic, 20 seeds, SD 0.17, two noise kinds.

Two combinations pass all five registered criteria: **the frozen circuit with OU noise at its own gain 1.15**,
and **Bessonnard with OU noise at gain 1.5**. So **Q6 is false** and **Q8 is true**.

| | frozen, OU, gain 1.15 | Bessonnard, OU, gain 1.5 | Bessonnard, OU, gain 1.15 | soft, OU, gain 1.15 | embryo |
| --- | --- | --- | --- | --- | --- |
| wild-type PrE | 0.584 | 0.558 | 0.476 | 0.426 | 0.40–0.60 |
| kept at half Fgf4 | 0.60 | 0.53 | 0.00 | 0.23 | 0.40–0.60 |
| AUC | 0.675 | 0.665 | 0.667 | 0.576 | 0.57–0.76 |
| null gives no PrE | yes | yes | yes | yes | yes |
| unresolved: max → end | 1.00 → 0.01 | 1.00 → 0.03 | 1.00 → 0.03 | 1.00 → 0.56 | — |
| **stage duration** | **2.0 units** | 16 (own units, 16% of run) | 20 (20%) | never resolves | **about 15 units** |

**My criterion 1 was badly specified and I am reporting it as such.** It asks only that the unresolved fraction
reach 0.50 and end below 0.25 — that a progenitor stage exist and resolve. It says nothing about how long it
lasts. The frozen circuit passes it with a stage of 2 units against the embryo's 15. The criterion is scored as
written (it passes), but it does not test the quantity the study was built to test. The duration row above is the
honest answer and it is the one finding I would carry forward.

Two further readings:

- **Correction to the 18 December screen.** Its headline, that the published tristable circuit does not fix the
  Fgf4 heterozygote, holds at the published operating point (kept 0.00, **Q5 true**) but is not a property of the
  circuit: at a 50% higher gain with the measured OU spread it keeps 0.53. The earlier conclusion was conditional
  on the operating point and on using a fixed spread.
- **Neither pass is adoptable, and the frozen one is already refuted in 3D.** Bessonnard's gain of 1.5 was picked
  from a scan against the outcome, which is what the freeze forbids. The frozen circuit's pass is at its own gain
  and was not picked — but that combination *is* `erk-spread-v1`, which in 3D kept 0.18, not 0.60. The grid
  overstates the kept share about threefold, as it did on 18 December (predicted 0.49–0.67, observed 0.18). So
  passing in the grid is not evidence the 3D model would pass, and my reading rule, applied literally, would send
  us to a 3D test already run and failed.

## 4. Scorecard

| # | Statement | Forecast | Outcome | Value |
| --- | --- | --- | --- | --- |
| Q1 | Frozen: coexpressing state not stable at wild-type dose | 0.85 | true | differential eigenvalue +1.222 |
| Q2 | Frozen: escape time falls ≥ 3× with the 17% spread | 0.80 | true | 4.19 → 0.88 units, 4.8× |
| Q3 | Bessonnard: coexpressing state is stable | 0.80 | **false** | saddle, +0.631 |
| Q4 | Bessonnard under OU: unresolved reaches 0.50 | 0.55 | true | 1.00 |
| Q5 | Bessonnard under OU at its published gain: kept < 0.25 | 0.70 | true | 0.00 |
| Q6 | No circuit passes all five criteria | 0.80 | **false** | two do |
| Q7 | Noise kind changes kept by more than 0.10 | 0.45 | true | 0.46 fixed vs 0.60 OU, 0.13 |
| Q8 | At least one circuit passes four of five | 0.30 | true | best 5 of 5 |
| Q9 | Soft circuit keeps coexpression over a wider band | 0.70 | true | 17.5–30.0 vs 1.5–2.5 units |

Seven true, Brier 0.280.

## 5. What follows

1. **The gap is a timescale, not a stability and not a noise amount.** The frozen circuit's post-cliff dynamics
   are about 10× too fast relative to the embryo's progenitor stage. That is a property of the circuit's rates,
   which are dimensionless and were never set against a measured gene-expression timescale.
2. **The admissible next step is a measurement, not a scan.** Under the freeze, a slower circuit is adoptable only
   with an independently measured rate — for example a measured NANOG or GATA6 protein half-life, or the measured
   time for an ICM cell to go from double-positive to single-positive. That is reading, not running, and it is
   the same shape as the conclusion the 18 December screen reached about the spread.
3. **Do not take the grid's passes to 3D.** The grid overstates the dose response about threefold; the one case
   where grid and 3D can be compared directly disagrees by that much.

## 6. Limits

- Grids have no division, no cavity, no commitment memory and no maturation clock; the 3D model has all four.
- The Bessonnard rebuild is the 18 December one, close to published but not exact, and its correlation time was
  set to 3.9 as registered even though its own rates are about 13× slower. Its stage duration therefore cannot be
  compared with the embryo in hours, only as a fraction of its run.
- The embryo's 15-unit double-positive stage is my mapping of Saiz 2016 (32 to about 120 cells) through the
  project's 12 h per doubling, not a figure read from a paper.
- The model's unresolved class includes both coexpressing and low-low cells; the frozen circuit's are
  coexpressing (checked yesterday on eight cells of one history), the soft circuit's were not checked.
- One classification rule per circuit; Bessonnard's is borrowed from Tosenberger 2017.
- Euler stepping at dt 0.002 (frozen, soft) and 0.005 (Bessonnard). Checked afterwards on the case the result
  leans on (`stepcheck.py`, frozen, OU, gain 1.15, same noise path at each step): wild-type PrE, half-dose PrE and
  kept are identical at dt 0.002, 0.001 and 0.0005 (0.584 / 0.348 / 0.60), and the stage duration moves from 1.86
  to 1.87 units. dt 0.004 is slightly off (0.568 / 0.334 / 0.59). The Bessonnard arm was not checked.
