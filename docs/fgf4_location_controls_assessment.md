# FGF4 location controls: assessment (fgf4-location-controls-v1)

Registered 12 December 2026 at 13:57, before any outcome. Run 13:58–14:42 on 6 GPU workers and scored the same
afternoon. Protocol: `docs/fgf4_location_controls_protocol.md`. Follows fgf4-source-location-v1
(`docs/fgf4_source_location_assessment.md`).

- **Completion.** 30 of 30 runs finished, all clean and aligned.
- **Matching gate.** Passed in every source run: the 99th percentile of |end-of-step mismatch| was 1.4e-3 to 1.9e-2.
- **The rules held exactly.** In every run, the recorded factors follow the arm's placement rule at every step up to
  64 cells, with zero deviation. The verifier checks the random orders against its own BLAKE2b keys.
- **Verification.** The independent verifier (`reviews/2026-12-12-claude-fgf4-location-controls-verify.py`, written
  before outcomes) matches `summary.json`.
- **Forecasts.** All 10 scored; 9 of 10 on the forecast side; Brier 0.132. The miss was C6: reversing the placement
  did not push the ICM towards EPI.

**Couplings on:**
- moving cells;
- cavity as a pocket body with the shell envelope;
- ligand compartment;
- the reference commitment memory;
- identity contrast in tensions and pocket pressure;
- the TE/ICM switch. It sets the weights in every source arm.

## Result

### 1. v1's re-sorting is reproducible (C2, C3 true)

Both the control and v1's ICM-source arm reproduce v1 in every category:
- at all 276 steps, the addresses, inside/outside flags, TE/ICM classes and label counts;
- at every mark, the labels.

So the three re-sorted histories of v1 are not an accident of float-level differences between runs.

### 2. Moving the same secretion anywhere re-sorts labels (C4, C5 true)

Cells whose NANOG/GATA6 label at 64 cells differs from the control (histories 1311–1315):

| arm | where v1's weights go | changed cells | whole embryo NANOG-high : GATA6-high |
|---|---|---|---|
| `rad_icmsrc` | least-polar (ICM-like) cells, v1's rule | 10, 0, 20, 0, 8 | 26:38, 32:32, 36:28, 32:32, 28:36 |
| `rad_mirror` | most-polar (TE-like) cells | 6, 0, 30, 0, 14 | 26:38, 32:32, 34:30, 32:32, 26:38 |
| `rad_rand1` | random cells | 13, 6, 22, 0, 1 | 32:31, 34:30, 34:30, 32:32, 33:31 |
| `rad_rand2` | random cells, second key | 2, 6, 9, 0, 0 | 30:34, 34:30, 33:31, 32:32, 32:32 |
| `rad_tesrc` | TE-only rule R(v), not matched | 0, 0, 0, 0, 0 | 32:32 in all five |

The control is 32:32 in all five.

- **Random placement re-sorts too.** It changes labels in 7 of 10 runs.
  - It shifts the ICM/TE balance of the field by less than 1% either way (8 ≤ t ≤ 12).
  - Yet it moves each cell's sensed level at least as much as v1's rule: the root-mean-square per-cell deviation
    from the control at t = 8 is about 1–2%, against 0.8–1.1% for v1's rule.
- **Reversed placement re-sorts as much as v1's rule**, in the same three histories.
- **Which histories move depends on the history.**
  - 1314 labels earliest (90% labelled at t = 9.75) and never keeps a change.
  - 1312 moves only under random placement.
  - 1311 and 1313 move under every matched placement.
  - 1315 moves under the two ordered placements (v1's rule and its reverse) and barely under random placement.
- **The label counts part from the control at t = 8.25–9.75**, the same window as in v1.

### 3. Each cell's own secretion sets its direction (C9 true)

A changed cell's *exposure* is the mean secretion factor of its lineage over 4.5 < t ≤ 10.

| arm | towards GATA6 | towards NANOG | unchanged cells |
|---|---|---|---|
| `rad_icmsrc` | 1.69 (22 cells) | 0.73 (16) | 1.00 |
| `rad_mirror` | 1.58 (30) | 0.88 (20) | 0.97 |
| `rad_rand1` | 1.26 (18) | 0.84 (24) | 0.99 |
| `rad_rand2` | 1.50 (8) | 0.87 (9) | 1.01 |

- Pooled over the random arms, the exposure was 1.33 (26 cells) towards GATA6 against 0.85 (33 cells) towards NANOG.
- So cells whose lineage secreted more while labels formed switched towards GATA6, and those that secreted less
  switched towards NANOG.
- **What they sensed.** At t = 8, before the counts part, the cells that later moved towards GATA6 sensed 1.2–1.5%
  more FGF4 than in the control, and those that moved towards NANOG 0.7–0.8% less. In `rad_rand2` both groups sensed
  less (−0.2% and −2.2%), still in that order.
- **Post hoc (labelled).** The order holds within each class at 64 cells, ICM and TE alike, in every arm.

### 4. So the ICM's direction follows who secretes, not the field (C8 true, C6 false)

- **v1's rule.** The ICM moves towards PrE because the ICM-like cells are the high secretors. Δshare (the change in
  the ICM NANOG share) is −0.169, 0, −0.058, 0, −0.211.
- **Random placement** gives no consistent ICM direction: mean Δshare +0.023, against −0.087 for v1's rule. When it
  shifts the ICM share at all, it is towards EPI: +0.109 once, and +0.022, +0.095, +0.009.
- **Reversed placement does not reliably push the ICM towards EPI.** Δshare is −0.091, 0, +0.067, 0, −0.003.
  - **Why (post hoc).** The rule acts on the lineage during t ≈ 4.5–10, but the class is read at 64 cells.
  - The ICM cells that moved towards GATA6 under reversed placement had exposure 1.36: their lineages secreted more
    than their share.
  - Every cell that moved towards GATA6 in that arm descended from a cell that was outside at t = 8, where that
    rule puts the high secretors. Some of those lineages ended up inside.
  - The ICM cells that moved towards NANOG had exposure 0.75.

### 5. The TE-only rule changes nothing that lasts (C7 false, as leaned)

- **Why it is weaker.** R(v) acts only once inner cells build up v, from about t = 8, and is milder:
  - window scale 1.45–1.55, against 2.9–3.2 for v1's rule;
  - per-cell deviation at t = 8 of 0.4–0.6%.
- **Its field shift is comparable.** It lowers the ICM/TE ratio by 1.1–1.3%, about two-thirds of v1's rise
  (1.6–2.1%) and opposite in sign.
- **Its changes heal.** It changed 14 labels at 44 cells in 1313 and 4 at 32 cells in 1314; none were left at 64 cells.
- **The field shift alone is not what moves labels.** A 1% ICM/TE shift without large per-cell differences in
  secretion re-sorts nothing.

### 6. Any redistribution of this size delays labelling (C10 true)

- **Delays.** The first step with 90% of cells labelled comes later than in the control:
  - in 7 of 10 random runs, by up to 3.1 units;
  - in 4 of 5 runs for v1's rule, by 0.4–1.9;
  - in all 5 for reversed placement (+0.25 to +2.0).
- **The TE-only rule** gives −1.1 to +0.5.

### 7. Shape is unaffected

Cavity water at the end is 448.1–448.3 pL in every arm.

## What this means

1. **v1's "location effect" is a per-cell dose effect, not a field effect.**
   - FGF4 is close to well mixed, so moving the source shifts the ICM/TE field by only 1–2%.
   - What re-sorts labels is giving some cells about 3× their normal secretion and others about 0.2× while labels
     form (t ≈ 8–10).
   - A cell that secretes more tends to become GATA6-high, and one that secretes less tends to become NANOG-high.
     This holds wherever the high secretors sit.
   - The ICM moved towards PrE in v1 only because the ICM-like cells were the ones secreting more.
2. **The label decision is sensitive at the 1% level in most histories.**
   - Changing what individual cells sense by about 1–2% during t ≈ 8–10 re-sorts 1–30 labels in three or four of
     five histories.
   - Only the history that labels earliest (1314) is immune. The clonal 32:32 survives only where labels form
     early, or where the perturbation is milder and later (the TE-only rule).
3. **The route is the cell's own site.**
   - Each cell reads the site its own secretion enters, and exchange is about 125 times loss. A cell secreting three
     times its share therefore reads about 1.6% more. That is enough to tip cells near the threshold.
   - In the model, secretion already rises with NANOG, so this route is a negative feedback on NANOG.
   - Whether embryos have an own-signal route this strong is a question for the model, not something this study
     tests. In embryos, the FGF4-making cells are the EPI precursors.
4. **For stage 3 (the Saiz recalibration with an ICM-only source):**
   - An ICM-only source will push the ICM towards PrE by 1–4 cells in about three of five histories, through this
     per-cell route.
   - Any other source of cell-to-cell difference in FGF4 output during t ≈ 8–10 would re-sort labels too.
   - So a calibrated ICM split is only as robust as the model's assumption that FGF4 output depends on nothing but
     NANOG.
   - Whether to proceed on that basis is your decision.
5. **The delay in labelling is generic.** Any comparable redistribution slows labelling by up to about 3 units. It
   does not make fates form a stage later (the constants check found them a stage too early).
6. **No identity → shape effect.** The cavity does not notice any of this.

## Limits

- **Sampling.**
  - Five histories. The outcome per history is reproducible (section 1), so the histories, not repeat runs, are the
    sampling unit.
  - Two random keys.
  - The exposure comparison pools 17–50 changed cells per arm (59 over the two random arms), not independent runs.
- **Rule details.**
  - The random keys are redrawn for each daughter, so the random set turns over at division.
  - In reversed placement, sisters with equal u are ordered by their position in the cell list.
  - The scale differs between placements because the weights meet different NANOG levels: window scale 1.9–3.3 for
    random placement, 2.3–3.3 reversed, 2.9–3.2 for v1's rule.
- **The TE-only rule is not matched** in timing or strength. Its null result says late and mild redistribution
  heals, not that TE secretion is inert.
- **Class is read at 64 cells**, while the decision happens during t ≈ 8–10. At t = 8 only 2–4 of 20 cells were
  inside. Section 4's explanation of C6 is post hoc.
- **Not blind.** The forecasts knew v1's outcomes.
- **A warning.** One RuntimeWarning (division by zero in `pocket_body.py` line 204) appeared once in the log, as in
  v1. All runs passed every check.
- **No data opened.** The Saiz litters were not opened or scored.

Post hoc description (labelled; section 6 added after the outcomes):
`reviews/2026-12-12-claude-fgf4-location-controls-posthoc.py`.

## Follow-up (12 December, evening)

fgf4-own-signal-v1 (`docs/fgf4_own_signal_assessment.md`) split each placement into the cell's own read of its
extra secretion and everything else. The own read alone brings back most of these changes in the same direction:
96% of its changed cells follow the own-secretion rule. The neighbours' part alone changes fewer cells, almost only
in history 1313, and against the rule. The direction rule found here is the cell's own read. v1's ICM shift also
comes through it.
