# Desk screen of fate circuits against gene dose

Written 18 December 2026 by Claude at the user's request ("Yes, screen them"). Desk work only: no 3D runs,
no change to the model or to any registered file. Scripts and outputs in the folder of the same name; every
run is a 25- or 64-cell grid solved in seconds on the CPU.

## Summary

- **Swapping in the published tristable circuit does not fix the Fgf4 heterozygote.** The Bessonnard 2014
  circuit has a real co-expression state, but at half Fgf4 it also gives no primitive endoderm. The repair I
  proposed this morning (make the double-positive state stable) is refuted.
- **What decides the dose response is how unevenly cells read the signal before they decide.** With the
  frozen circuit, a cell-to-cell spread of at least about 5% (coefficient of variation) in the signal each cell
  reads makes half Fgf4 keep 43–48% of the wild-type share (Kang 2013: about 40–60%). Below 2% it keeps none.
- **The 3D model's cells read almost the same signal:** spread 0.0% before 32 cells, 0.3% at 60 cells, 1.0%
  in the cavity study at 64 cells. That is why the 3D model falls off the cliff.
- **A short signalling range does not create that spread.** It only amplifies differences that already exist,
  and at half dose none do. The spread must be present before the decision, from some other source.
- **The wild-type split does not depend on the spread** (58% at every size tested), so adding it would not
  disturb the frozen configuration's wild-type results.

## 1. Rebuilding the published circuit

Bessonnard et al. 2014 (Development 141:3637). Equations S1–S5 are images in the supplement, so the structure is
taken from De Mot et al. 2016 (Biophysical Journal 110:710), main-text Eqs 1–5, by the same group. All constants
come from Bessonnard Table S1 (supplement text), coupling from Eq. S6 (5 × 5 periodic grid, each cell reads the
mean of its own and its four neighbours' secreted Fgf4, times 1 + γᵢ with γᵢ uniform in ±10%), initial state
G = N = 0, FR = 2.8, ERK = 0.25, Fs = 0.07. Fates: Epi if Nanog ≥ 10 × Gata6, PrE if the reverse, otherwise ICM
(Tosenberger 2017's rule; Bessonnard's own rule was not found).

| Check (20 histories, t = 100) | Rebuilt | Published |
|---|---|---|
| Wild type, Epi / PrE / ICM % | 48.0 / 41.6 / 10.4 | 42.0 / 46.4 / 11.6 |
| Gata6 synthesis × 0.85, PrE % | 36.4 (18.6 at t = 30) | 30.1 |

Close, not exact (about one standard deviation). The published Gata6 figure counts cells by their state at
t = 30, which I could not match exactly. Good enough to screen structure; not a validated reimplementation.

## 2. The screen (each circuit on the same grid with the same ±10% spread)

PrE % of all cells at the end; "kept" is the share relative to wild type.

| Condition | Bessonnard circuit | Frozen circuit | Embryo |
|---|---|---|---|
| Wild type | 41.6 | 58.2 | about 45 |
| Fgf4 × 0.75 | 33.4 | — | |
| **Fgf4 × 0.5** | **0.0** (kept 0) | **29.2** (kept 0.50) | kept about 0.4–0.6 (Kang 2013) |
| Fgf4 × 0 | 0.0 | 0.0 | 0 |
| Gata6 × 0.85 | 36.4 | — | |
| **Gata6 × 0.5** | **0.0** | **46.8** (kept 0.80) | reduced, not absent (Schrode 2014) |
| Gata6 × 0 | 0.0 | 0.0 | 0 |
| Co-expression at t = 10 (both markers > 0.3) | 96% of cells | none: no such state | all inner cells to 32 cells |

- The Bessonnard circuit passes the co-expression, wild-type and null criteria and fails both half doses.
  Its authors model the Gata6 heterozygote as a 15% cut in synthesis, because they measured GATA6 protein only
  19–32% lower in heterozygotes; at that cut it does give reduced primitive endoderm.
- It needs a ±30% spread to keep even 18% at half Fgf4. The frozen circuit is the more dose-tolerant of the two.

## 3. How much spread the frozen circuit needs

Normal spread in the signal each cell reads, fixed per cell, 40 histories:

| Spread (CV) | Wild type PrE % | Half Fgf4 PrE % | Kept |
|---|---|---|---|
| 1% | 58.0 | 0.0 | 0.00 |
| 2% | 58.2 | 2.9 | 0.05 |
| 3% | 58.1 | 14.6 | 0.25 |
| 4% | 58.3 | 22.4 | 0.38 |
| 5% | 58.3 | 24.8 | 0.43 |
| 6% | 58.2 | 26.5 | 0.46 |
| 8–10% | 58 | 28 | 0.48 |

The kept share levels off near one half once the spread passes about 5%, so the result does not need the spread
tuned: any value from 5% up passes Kang's range. Uniform spreads give the same picture (±5% keeps 0.25, ±7.5% and
above keep 0.48–0.50).

**The mechanism is a threshold.** At half dose the uniform state is stable, so primitive endoderm forms only from
cells that read enough extra signal to cross the fold. The kept share is the fraction of cells beyond it.

## 4. The 3D model's spread, measured from saved runs

| Runs | Stage | Spread (CV) of the signal read |
|---|---|---|
| half-dose runs 1501, 1503 | before 32 cells | 0.0% |
| same | 32–64 cells | 0.3% |
| same | 64–128 cells | 0.2–0.5% |
| cavity study control 1501 | 64 cells | 1.0% |

Ten times below what the dose response needs. In the 3D model cell geometry differs, but signal exchange is fast
enough that every cell reads nearly the pool value. This also explains why fates are too synchronous: every cell
reads the same signal and leaves at the same time.

## 5. Short signalling range does not supply the spread

64-cell periodic sheet, each cell reads a distance-weighted average with range λ (cell diameters), one
fluctuation of ±0.1% at t = 0 only, no persistent spread:

- At half dose: 0% PrE at every range from well-mixed to 0.25 cell diameters, and the end spread stays 0%.
- At wild-type dose a range of 1–1.5 diameters creates a large spread (7–13%), but only after fates diverge,
  because neighbours of a NANOG-high cell read more signal. At a range of 0.35 or less, the cell's own secretion
  dominates and no cell decides at all.

So locality cannot rescue the heterozygote. The spread has to exist before the decision and not come from it.

## 6. Correction to this morning's note

`reviews/2026-12-18-claude-dose-cliff.md` proposed that a stable double-positive state, as in Bessonnard and
De Mot, would make the response graded. That is wrong: their circuit has that state and still falls off the same
cliff. The threshold calculation in that note stands; the proposed repair does not.

## 7. What this means

The missing ingredient is a **persistent cell-to-cell difference in signal sensitivity of about 5% or more,
present by the 16–32-cell stage.** Two ways to supply it, which is a decision for the user:

1. **From a measurement.** If single-cell data give the early spread in Fgf receptor or Fgf4 expression, that
   value is admissible under the freeze rule. It is a per-cell difference, which sits awkwardly with the
   equation-driven strategy of 26 November. I recall single-cell studies reporting Fgf4/Fgfr2 heterogeneity
   around the 32-cell stage (for example Ohnishi et al. 2014) but have not checked them.
2. **From cell history.** The spread arises deterministically, for example from when a cell became internal.
   That fits the equation-driven strategy but needs a new mechanism linking history to receptor level, and
   whether internalization timing biases fate is contested (I recall Morris et al. 2010 against Yamanaka et al.
   2010; not checked).

Either way the first step is reading, not running: does a measured early spread of at least 5% exist? If the
measured spread is below about 3%, this route is closed at no cost.

## Limits

- Grid models without division, cavity or the commitment memory and reaction clock of the frozen configuration.
- The Bessonnard rebuild is close but not exact, and two of its equation exponents were read from flattened text.
- One classification rule per circuit; the Bessonnard rule is borrowed from Tosenberger 2017.
- Fixed per-cell spreads only; a spread that changes over time was not tested.

## Sources

- Bessonnard et al. 2014, article: https://journals.biologists.com/dev/article/141/19/3637/46441/Gata6-Nanog-and-Erk-signaling-control-cell-fate-in
- Bessonnard et al. 2014, supplement (Table S1, Eq. S6): https://journals.biologists.com/dev/article-supplement/46441/pdf/dev109678_supp/
- De Mot et al. 2016: https://pmc.ncbi.nlm.nih.gov/articles/PMC4744165
- Tosenberger et al. 2017: https://pmc.ncbi.nlm.nih.gov/articles/PMC5466652
