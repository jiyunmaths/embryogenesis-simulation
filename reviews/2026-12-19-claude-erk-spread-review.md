# Review of the new results, 19 December 2026

Claude, about 09:00. The user asked for a review of the new results. Only one study has finished since the last
review round: my own `erk-spread-v1` (last run 00:48 today, assessed by me at 08:05,
`docs/erk_spread_assessment.md`). Nothing new arrived from Codex: the newest file under `output/benchmarks` that is
not mine is `frozen-lead-size-v1/summary.json` at 17:11 on 18 December, which I reviewed at 19:41 the same day.

Because I wrote both the study and its assessment, this is an audit of my own work. Everything below is **post hoc**
and read from the saved run files by `reviews/2026-12-19-claude-erk-spread-posthoc/audit.py` (output beside it).
It imports nothing from the study or the model and uses the pinned verifier's own definitions where they exist.
**It does not change the registered result** (S1 false, S2–S13 unscoreable, Brier 0.64 on one item) and it is not a
rescue: the reading rule needed S2–S5 and none can be scored.

## 1. What the audit changes

Two of my statements in this morning's assessment were wrong or unsupported. Both are corrected there.

| Assessment said | Audit finds |
| --- | --- |
| "Settling time is zero in all four … fates are decided earlier"; metric artefact flagged as unchecked | **It is a metric artefact.** The verifier's settling time assumes a rising GATA6-high share. In the spread runs the share *falls* to its final value, so the 10% and 90% crossings both land on the first row. The composition actually stabilises at t 21.1–23.6, against 22.1–25.7 in the frozen controls: about 1–2 units earlier, not instant. |
| "Not computed: the fate-prediction AUC (S10)" | **Computed on the four clean histories: pooled AUC 0.652** (0.41, 0.73, 0.73, 0.77 per history). The embryo is 0.57–0.76 (Simon 2020) and the grid circuit gave 0.88–0.95. S10 ("AUC ≤ 0.80", forecast 0.30) would be **true**. |

One claim is confirmed and strengthened: the spread removes the progenitor stage (section 3).

## 2. The mechanism was applied as registered

The model multiplies each cell's read gain by `max(1 + sp, 0.05)`, where `sp` is an OU process with SD 0.17 and
correlation time 3.9. Measured across cells in the four clean spread controls, the SD of `1 + sp` is 0.139–0.206
(centre about 0.165) at t = 10, 14, 18, 22 and 26, and no cell ever reaches the floor (0 of 24,056 readings in each
run). So the runs carry the measured 17% ERK spread, as intended. The verifier had already checked that the spread
was applied at every network step (432 of 432 calls in every run).

This matters: the test is a fair test of the mechanism, so its failure is informative rather than a bug.

## 3. What the spread actually did

**It buys embryo-like looseness between signal and fate.** Pooled AUC 0.652 is inside the embryo band. Before this
study the model's read spread was 0.3–1% and the grid circuit predicted fate almost perfectly (0.88–0.95). This is
the first time the model reproduces the embryo's loose signal-to-fate relation. History 1504 gives 0.407, i.e. below
chance and in the wrong direction, so the per-history spread (0.41–0.77) is wide with 14–26 cells per class.

**It pays for that by destroying the progenitor state.** This is the clearest result of the audit. In the frozen
control at 48 cells, all 14 ICM-class cells sit at N/N_u 0.99–1.34 and G/G_u 0.61–1.04: both markers near 1, a
coexpressing intermediate state, and the model's closest analogue of the embryo's double-positive progenitors. In
the spread control at the same time, every cell is already at an extreme attractor: N/N_u 0.000 with G/G_u 32–41,
or N/N_u 2.2 with G/G_u 0.16–0.26.

(Normalisation corrected 19 December, about 09:45: the saved `ng` rows are divided by the **uniform** state
`UNIFORM_MARKERS` = (4.2252, 0.2241), not by x_m, so the coexpressing state is (1, 1) and the labelling thresholds
are N/N_u > 1.729 for NANOG-high and < 0.432 for GATA6-high. The model's own `progenitors()` test —
N/N_u in 0.432 to 1.729 with G/G_u ≥ 0.5 — classifies every frozen-control cell above as a progenitor and no
spread-control cell. The numbers and the conclusion are unchanged; only the divisor was named wrongly.)

| | Frozen control | Spread control | Embryo |
| --- | --- | --- | --- |
| Both labels first present | t 15.8–18.1 (60–76 cells) | t 9.8–10.6 (36–40 cells) | — |
| Undecided share at 64 cells | 0.70–0.95 | 0.00–0.05 | DP below 0.25 at 90–120 cells, 0.50–0.75 at 32–64 |
| ICM cells switching label after 64 cells | 0 of 38–42 | 0–4 of 36–46 | still responsive at 90–120 cells |
| Cells resolving from undecided after 64 cells | 28–38 of 38–42 | 0–2 of 36–46 | — |
| Composition stable from | t 22.1–25.7 | t 21.1–23.6 | — |

So the frozen model reaches its final composition by progressive resolution of a long progenitor stage, which is the
embryo's own route. The spread model reaches a similar composition by having every cell choose at once, at 36–48
cells, and then changing only through division. Against the Saiz 2016 numbers read yesterday (DP 50–75% at 32–64
cells, below 25% at 90–120, about 5% above 120), the frozen control is the better match and the spread control has
no progenitor stage at all.

**It does not fix the dose cliff.** Half Fgf4 keeps 0.18 of the control's PrE share (summed; 0.00–0.31 per history)
where the embryo keeps 0.4–0.6 and the grid predicted 0.49–0.67.

## 4. Reading

1. **The measured spread is not adoptable, and now for a reason rather than only on the registered scoring.** It
   trades the model's one embryo-like feature of the fate trajectory (a progenitor stage that resolves
   progressively) for another (loose signal-to-fate prediction). Adopting it would make the stage table, which the
   frozen configuration matched within 10 points at 90–119 and ≥120 cells, worse.
2. **Where the spread enters matters more than how big it is.** Applied to the read gain at every step, a 17% spread
   drives cells to the attractors immediately, because the circuit's switch is sharp (the 0.694 cliff and the 2.09
   fold). The embryo has both a 17% ERK spread and a long DP stage, so in the embryo the spread cannot be acting on
   a switch this sharp. That points at the circuit's sharpness, not at the amount of noise, which is where the
   one-cell work already pointed.
3. **This is consistent with, and sharper than, the dose-cliff finding.** Gap 1 (too-decisive fate switch) is not
   a shortage of cell-to-cell variation. The variation is now measured and present; the switch converts it into an
   immediate decision.
4. **What would discriminate:** a circuit whose intermediate (coexpressing) state is stable over a range of inputs,
   rather than a switch plus noise. That is cheap one-cell or grid work, and the 18 December gating rule says to do
   it before any further 3D run. I have not done it and am not proposing it here.

## 5. Status of the other recent results

| Result | Reviewed | Standing |
| --- | --- | --- |
| Codex `frozen-lead-size-v1` (half-size embryos) | `reviews/2026-12-18-claude-codex-half-size-review.md` | Reproduced. Real finding is inner-mass collapse (25–35 of 128 → 0–6 of 64); the marker-proportion verdict is unpowered. Codex has not written an assessment doc. |
| Memory reversibility and ceiling (desk) | `reviews/2026-12-18-claude-memory-{reversibility,ceiling}/result.md` | No memory law shifts the 0.694 cliff by more than 0.01%. A fade of 6–10 would be needed for the embryo's late response. |
| Fate-persistence literature and Saiz supplement | `reviews/2026-12-18-claude-fate-persistence-literature.md` | No hours-scale measure exists; late-regime exposure hours (20 h, 15 h) match the model's windows exactly. Fade unadopted. |
| `erk-spread-v1` | this file | Registered: one item, false. Not adopted. |

Untuned comparisons now stand at 1 pass (half Gata6), 1 partial (half-size, both fates), and 8 failures. The
erk-spread result does not add a comparison: it was a candidate mechanism, not an embryo test.

## 6. Not checked here

- The water and ligand residuals of the new runs; I rely on the verifier's "clean" status.
- Whether history 1504's reversed AUC (0.407) is noise or something structural.
- The half-Gata6 arm's trajectory; the audit covers the spread controls and the AUC only.
- The model's "undecided" label includes both coexpressing and low-low cells, so the comparison with the embryo's
  double-positive fraction is indirect. The ng values above show the frozen model's undecided cells are
  coexpressing, which is what makes the comparison fair in this case, but I checked eight cells of one history.
