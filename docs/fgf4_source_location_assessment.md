# FGF4 from the ICM at the normal total: assessment (fgf4-source-location-v1)

Registered 12 December 2026 at 08:40, before any outcome. Run 08:40–09:30 on 5 GPU workers and scored the same
morning. Protocol: `docs/fgf4_source_location_protocol.md`.

- **Completion.** 25 of 25 runs finished, all clean and aligned.
- **Matching gate.** Passed in every source run. The 99th percentile of |end-of-step mismatch| was ≤ 0.015 in the
  ICM-source arms and about 5e-6 in the 1/1000 arm.
- **Verification.** The independent verifier (`reviews/2026-12-12-claude-fgf4-source-location-verify.py`, written
  before outcomes) matches `summary.json`. It recomputes the field measures from the per-cell levels with its own code.
- **Forecasts.** All 10 scored; 7 of 10 on the forecast side; Brier 0.229. The misses:
  - **S2.** My replay tolerance was too strict; see section 5.
  - **S4 and S6.** I expected the ICM source to leave labels almost unchanged. It re-sorted them in three histories.

**Couplings on:** moving cells, cavity as a pocket body, shell envelope, ligand compartment, the reference commitment
memory, and the TE/ICM switch. The switch sets the FGF4 source in the ICM-source arms.

## Result

### 1. FGF4 in the model is close to well mixed (S8 false, S9 true, as forecast)

- **Exchange versus loss.** At 44 cells, a cell's ligand exchange with its neighbours is 123–133 times its local
  loss on the radial chassis (median per history) and 101–107 times on the reference chassis. My pre-run estimate
  was about 100.
- **The control field is flat.** With every cell secreting (`rad_all`), the FGF4 level cells sense varies by a
  coefficient of variation of 2–4% at 44 cells.
- **Moving the source barely moves the field.** With the ICM as the source:
  - ICM-class cells secrete 2.5–3.2 times their normal amount while labels form, and 2.9–3.9 times at 64 cells.
  - TE-class cells secrete 0.17–0.33 times.
  - Yet the ICM's sensed level rises relative to the TE's by only 1.4–2.6% at 44 cells.

### 2. FGF4 from the ICM at the normal total makes PrE (S3 true)

At 64 cells on the radial chassis (histories 1311–1315):

| arm | ICM NANOG-high : GATA6-high | whole embryo NANOG-high : GATA6-high |
|---|---|---|
| `rad_all` (every cell) | 10:12, 10:11, 9:14, 9:11, 10:9 | 32:32 in all five |
| `rad_icmsrc` (ICM source, same total) | 6:15, 10:11, 8:16, 9:11, 6:13 | 26:38, 32:32, 36:28, 32:32, 28:36 |
| `rad_milli` (same pattern, 1/1000 strength) | identical to `rad_all` | identical to `rad_all` |

- In v2, the ICM source at its own reduced total made no GATA6-high cell. Restoring the total brings back 11–16
  GATA6-high ICM cells per history.
- So the frozen network does not need a new response to make PrE from an ICM source. It needs the ICM to secrete about
  three times as much.

### 3. That 2% shift still re-sorts labels in three of five histories (S4, S6 false; S10 true)

- **The floor is zero.** The 1/1000-strength arm changes no label at 64 cells in any history, so the label decisions
  are stable to changes of this shape about 1000 times smaller.
- **Two histories don't move.** In 1312 and 1314, every label at 64 cells is the same as in the control. Both were
  fully clonal in the control: one founder clone all NANOG-high, the other all GATA6-high. So was 1311, which did
  move, so clonality alone does not explain which histories hold.
- **Three histories re-sort.** In 1311, 1313 and 1315, labels change in 10, 20 and 8 cells, inner and outer, in both
  directions.
  - **The ICM moves towards PrE every time.** The ICM NANOG share falls from 0.45 to 0.29, 0.39 to 0.33 and 0.53 to
    0.32. That is 1–4 fewer NANOG-high ICM cells.
  - **Why S5 still failed.** S5 needed the share to fall in at least four histories; the other two did not move at
    all.
- **The whole-embryo clonal 32:32 breaks.** In the same three histories the split becomes 26:38, 36:28 and 28:36. The
  outer cells re-sort in both directions, so there is no simple "TE becomes NANOG".
- **Labels form later.** 90% of cells carry a label 0.4–1.9 units later in four histories, and at the same time in
  1312.
- **When it acts.** The label counts of the two runs first part at t = 8.4–9.75, while labels are forming. In 1312 and
  1314 those early differences heal. In the other three they persist.
- **Location effects beyond the floor.** By the rule registered beforehand, a history counts as a location effect when
  its label distance from the control exceeds the 1/1000 arm's. Here that is 1311, 1313 and 1315 (distances 7, 3 and 8
  against 0).

### 4. The reference chassis barely responds (S7 true)

- **No ICM while labels form.** The reference chassis has no ICM-class cell at 32 or 44 cells.
  - At 32 cells every cell is TE with similar u, so the rule's factor is about 1 everywhere.
  - Redistribution starts after 32 cells: unresolved cells secrete 5.5–6.8 times their normal amount at 44 cells, and
    ICM-class cells 6–14 times at 64 cells.
- **Labels are mostly settled by then.** Four histories label 90% of their cells by t = 9.75–11.25 and do not change.
  Only 1313 moves, from 39:22 to 38:24; it is the history that labels late, at t = 17.1 in the control.

### 5. The controls reproduce v2 in every category, but not bit for bit (S2 false)

- **Categories match exactly.** All ten every-cell runs match v2's layer arms at all 276 steps (each cell's
  address, inner flag and class) and in the labels at every mark.
- **Floats do not.** The switch values u and v differ by 1e-12 to 2e-6, and cavity water by up to 1.4e-7 pL.
- **Why S2 failed.** I registered a tolerance of 1e-9 on u and v, so S2 is false as scored.
- **The likely cause** is that the runs are not bitwise repeatable, most likely the summation order of the GPU energy
  gradient. This was not tested.
- **The comparisons still hold.** The 1/1000 arm shows that label decisions are stable to perturbations far larger
  than these.

### 6. Shape is unaffected

Cavity water at the end differs by at most 0.1 pL between arms: 448.1–448.3 pL radial, 694.5–694.6 pL reference.

## What this means

1. **FGF4 behaves as a whole-embryo signal in the model.** Exchange between cells is about 100–130 times faster than
   local loss. Putting all the secretion into the ICM shifts the field towards the ICM by only about 2%.
2. **The frozen network can make PrE from FGF4 secreted by the ICM alone.** On the radial chassis the ICM must secrete
   about three times its current amount while labels form. On the reference chassis the scale is 11–14 during label
   formation: no ICM exists yet, so the whole total falls on a few unresolved cells.
3. **The 2% shift still matters for which cells and how many.**
   - **Why a small shift counts.** The NANOG/GATA6 decision amplifies small differences while it forms; this is the
     same property that turns the zygote's 1e-4 cue into a clonal pattern.
   - **The result.** In three of five histories, the ICM-only source:
     - ends the ICM 1–4 NANOG-high cells poorer;
     - breaks the clonal 32:32;
     - forms labels up to 1.9 units later.
   - **For stage 3.** A secretion rescale alone gives PrE, but not the same ICM split as the every-cell model. With
     the ICM source, the ICM NANOG share at 64 cells spans 0.29–0.48 across histories, against 0.39–0.53 with every
     cell secreting.
   - **What stage 3 needs.** Recalibrating against the Saiz data would have to fit the dose and accept or refit this
     shift. That is your decision.
4. **No identity → shape effect here.** The cavity does not notice the re-sorting.

## Limits

- **Matching is state-wise.** The total follows the labels it helps to set. At 44 cells the mean sensed level is 3.9
  in 1311 and 1315, where more cells became GATA6-high, and 4.6 in 1313, against 4.3–4.5 in the controls.
- **The floor is pattern-specific.** The 1/1000 arm tests the same pattern at lower strength, not a location-neutral
  change of the same 2% size. So "location" here means this ICM-biased shift. A random shift of similar size might also
  re-sort labels; that was not tested.
- **The TE source is not zero.** R(u) leaves TE cells 6% of their weight. Scaled, that is 0.17–0.33 of normal.
- **Protocol reasoning, corrected.** The protocol turned the exchange/loss ratio into a screening length of about 10
  cell spacings. That ignored how the exchange divides among 6–10 neighbours; about 3–5 spacings is the better figure.
  The forecasts rested on the measured kind of uniformity, which held.
- **Chassis.**
  - The radial chassis imposes its division axis.
  - The reference chassis has no ICM while labels form.
- **Scope of the items.** The scored items use labels at 64 cells. The Saiz litters were not scored.
- **Repeatability.** The runs are repeatable in every category but not bit for bit.
- **A warning.** One RuntimeWarning (division by zero in `pocket_body.py` line 204, a body with zero water) appeared
  once in the log. All runs passed every check. v2's log had none.
- **Not blind.** The forecasts knew v2's controls.

Post hoc description (labelled): `reviews/2026-12-12-claude-fgf4-source-location-posthoc.py`.

**Follow-up (12 December, afternoon).** fgf4-location-controls-v1 (`docs/fgf4_location_controls_assessment.md`) tested
whether any comparable shift would re-sort labels. It replayed this study's control and ICM-source arm exactly, in
every category. Giving the same weights to random cells or to the most TE-like cells also re-sorts labels. Each
changed cell's direction follows its own lineage's secretion while labels form: more secretion goes towards GATA6,
less towards NANOG. So the ICM's shift towards PrE here comes from the ICM cells being the high secretors, not from
the ~2% field shift.
