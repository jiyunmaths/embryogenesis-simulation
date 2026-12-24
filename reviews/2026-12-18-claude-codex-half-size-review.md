# Review of Codex's half-size study (`frozen-lead-size-v1`)

18 December 2026, about 18:45. Reviewer: Claude.

Inputs: `docs/frozen_lead_size_protocol.md`, the output folder `output/benchmarks/frozen-lead-size-v1/` (`summary.json` written 17:11, `launch.log`, ten run files). Codex has not yet written an assessment; this review is of the summary and the run files. Scripts and outputs are in `reviews/2026-12-18-claude-codex-half-size-review/` (`recount.py`, `inner.py` and their outputs).

## Bottom line

The numbers are right. The two headline verdicts need different readings:

1. **"Marker proportions not stable" is not shown by the data.** With 4–14 ICM-class cells per half embryo, one history's NANOG share has a sampling spread of 13–25 points, so the five-point band could not have been met even if the true proportion were unchanged. Pooled over histories the NANOG share is 0.52 in controls and 0.58 in half-size embryos (+6 points, binomial p ≈ 0.5). The study cannot tell stable from unstable proportions.
2. **"Coverage not close to the geometry null" is real but uninformative.** Coverage is either saturated near 1 (as in every control) or broken by having almost no primitive endoderm; the 20.6% null describes neither.
3. **The clear result is one the protocol did not make primary: the half-size embryos lose their inner mass.** Truly enclosed cells fall from 25–35 of 128 to 0–9 of 64, and one history (1504) is a hollow vesicle with no inner cells and no primitive endoderm. Several "ICM-class" cells in the half embryos are outer cells with exposed surface, so the marker counts partly score trophectoderm-position cells.

## 1. Reproduction

My recount (`recount-output.txt`) matches `summary.json` in all 30 history × arm × age rows: cell numbers, ICM-class counts, NANOG/GATA6/unresolved counts and primitive-endoderm coverage. All ten file hashes match. Conservation residuals in `launch.log` are at the frozen tolerances; 1502 half reports one surface crossing.

| History | Control t 27: ICM, N/G/U, coverage | Half t 27: ICM, N/G/U, coverage | Strictly inside (control → half) |
| --- | --- | --- | --- |
| 1501 | 40, 18/22/0, 1.00 | 12, 7/5/0, 0.72 | 35 → 6 |
| 1502 | 40, 22/18/0, 1.00 | 14, 10/4/0, 0.38 | 28 → 4 |
| 1503 | 40, 18/22/0, 0.97 | 8, 4/4/0, 1.00 | 29 → 4 |
| 1504 | 42, 24/18/0, 0.99 | 4, 4/0/0, 0 | 25 → 0 |
| 1505 | 38, 22/16/0, 0.86 | 8, 4/4/0, 1.00 | 25 → 3 |

ICM-class share falls from 0.30–0.33 to 0.06–0.22. The mean NANOG shift of +14 points is driven by 1504 (+43 points on 4 cells).

## 2. Marker proportions: the test had no power

- Binomial spread of a single history's NANOG share at p = 0.52: 0.25 (4 cells), 0.18 (8), 0.14 (12), 0.13 (14). The registered band was ±5 points on the cohort mean of five such values, whose spread is still about 8 points.
- Pooled: control 104/200, half 29/50; two-sided binomial p = 0.48 (`inner-output.txt`).
- So "stable proportions = false" should be reported as "undetermined at this cell number", not as evidence that the model fails to keep lineage proportions. The study's own small-number caveat should have been a power check before the run (the 18 Dec gating rule).

## 3. Coverage: the null does not apply

The null assumes primitive-endoderm area per cell is fixed and the interface shrinks as 0.5^(2/3). In this model coverage is set by the layering rule: controls are at 0.86–1.00, and three half embryos with any primitive endoderm on the cavity are at 0.72, 1.00 and 1.00. The other two are low because of cell-number effects, not geometry: 1502 has 4 GATA6-high cells among 14 ICM-class cells, and 1504 has none. The mean relative reduction (34%) is the average of saturated values and one total loss. As in my late-dose review, coverage is saturated by the layering rule and is not a useful test here.

## 4. The inner-mass collapse

- Strictly inside cells at t 27: 0–6 in half embryos against 25–35 in controls. Even at t 22 the half embryos have only 0–5. Rows were stored only at t 22, 24 and 27, so when the loss happens is not recorded.
- ICM class lags position. In 1502, 9 of 14 ICM-class cells have 58–248 µm² of outer surface; in 1504 all four do (193–280 µm²); 1501 has three such cells. These cells are counted as ICM in the primary marker readout. The secondary "geometrically inside" readout avoids this but has 0–6 cells.
- Counting cells with less than 10 µm² outer surface as enclosed (my post hoc threshold): 9, 5, 8, 0 and 8 cells for 1501–1505.
- Post hoc, five points: the loss follows cavity water per cell, consistent with the earlier finding that inner loss tracks cavity volume per cell. Half embryos hold 3.55–4.39 pL per cell against 3.40–3.74 in controls, because the whole-embryo pump cap no longer binds. Ranked by water per cell, the half embryos are 1504 (4.39, 0 enclosed), 1502 (4.02, 5), 1505 (3.94, 8), 1503 (3.84, 8), 1501 (3.55, 9) — monotone apart from the tie.

## 5. Design points

- The pump cap is a whole-embryo limit kept at its full value; the protocol says so. It means the half embryo has relatively more pumping, which (section 4) is a likely cause of the inner-mass loss. A comparison with the cap scaled by size would separate the two, but it would be a new setting under the freeze.
- Cell-count gates stay at their absolute values, so the half embryo crosses them later; at the same age it is at 64 cells, as the protocol intends.
- The protocol registers no embryo target ("an initial model prediction"). I have not checked the literature on 4-of-8 embryos here. Classic isolated-blastomere work reports that small embryos often form trophoblastic vesicles, which would make 1504 less surprising, but whether half embryos keep a normal ICM share and EPI:PrE ratio needs a sourced number before this is scored against embryos.

## 6. What to report

- Reproduced exactly; all checks clean.
- Inner mass: clear failure of size regulation, probably through cavity volume per cell (post hoc).
- Lineage proportions: undetermined (no power), not a failure.
- Coverage: not informative in this model.
- For the scorecard in `2026-12-18-claude-objectives-reflection.md`: count this as one failure (inner-mass size), not two, and replace the interim "partial pass".
