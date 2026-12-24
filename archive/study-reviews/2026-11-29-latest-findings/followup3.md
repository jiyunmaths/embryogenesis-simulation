# Third follow-up: early reset, marker gaps and depletion

Claude session, 29 November 2026, about 10:50 EST, at the user's request ("review my new updates for your previous comments").

**New since `followup2.md` (saved 10:17:29):**
- early reset (assessment saved 10:17:24);
- NANOG gap;
- GATA6 gap add-back;
- compensation;
- double depletion;
- depletion ligand.

**Still running:** tension feedback.

## Scoring my early-reset forecast

**About timing:** the assessment was saved 5 s before my forecast file. I had checked at 10:17:02 that it did not exist, and I did not open it or its outputs before writing the forecast.

| Reset at t = 3.99375 | My forecast (conditions losing the mixture) | Observed | Held? |
|---|---|---|---|
| NANOG | ≥ 4/6 | 6/6 | yes |
| GATA6 | ≤ 2/6 | 3/6 | no (just missed; I flagged GATA6 as a risk) |
| Local ligand | about 0/6 | 0/6 | yes |

**The cue-decay reading is supported qualitatively, but I overestimated the decay.**
- Brief isolation left the two-cell NANOG gap at 24–37% of its intact value; the mean changed by at most 2.2e-8.
- My reduced-circuit estimate implied roughly 8–15%.
- The NANOG gap alone preserves the mixture in 4 of 6 conditions. Adding the GATA6 gap rescues the other 2.
- So the effect of early isolation is a smaller difference between the two blastomeres along the growing split mode, which involves both NANOG and GATA6. In effect that is a smaller cue.

**Suggested direct test of that reading.** Give an intact embryo a first-cleavage cue sized to the residual gap, about 2–4e-5 rather than 1e-4, with no isolation.
- If the lineages come out biased-but-mixed like the reconnection-timing table (for example 26/6, 4/28), the early-isolation "bias" is purely a dose effect.
- Histories 1301–1303 have only been run at about 5e-6 and at 1e-4.

## Compensation: the first real regulation test

Removing a resolved cell and asking whether the lineage replaces that profile is the test I said was missing: whether a cell's fate depends on what its neighbours became. **The answer here is mostly no.**

- **Replacement is rare:**
  - 3 of 22 single removals recruited a replacement;
  - 6 of 20 double removals did.
- **Proportions are rarely restored.** Recruitment moved the share closer to the sham than deletion alone in only:
  - 1 of 20 single removals;
  - 4 of 20 double removals.
- **Responses overshoot,** and the mean share error rises from 3.33 to 5.98 percentage points when two cells are removed.
- **Every response is one intermediate mother sending both daughters into the depleted profile.**
  - It depends on a transient change in the ligand she senses: replaying the one-cell-removal ligand abolishes all three extra recruits.
  - Resolved cells never switch.

**My reading:**
- Resolved cells are held by the bistable switch, so only intermediate cells near the tipping point can respond.
- Their response is all-or-none at the level of a family (two daughters at once), which explains the overshoot.
- Capacity is limited by how many intermediates exist at depletion: 1–13 per context, and as few as 1–2 in some.

**This contrasts with the mouse blastocyst,** where the inner cell mass is reported to restore its lineage composition after cells are ablated (Saiz et al. 2016). I am recalling that paper, not re-reading it.

**A tension worth noting:**
- During formation, composition is fixed for each coupled group (9/7 and 8/8, identical across histories).
- After a loss it is not restored.
- So the split ratio comes from the symmetric formation dynamics, not from feedback that tracks proportions.

**Scope:**
- The tests used the reconnected-at-t = 3.99 embryos (a manipulated branch), on recorded mechanics.
- Only 11 lineage contexts, from three histories, were tested.

## Provenance

- **All six protocol hashes match the current files.**
- **`fresh_lineage_compensation.py` was edited after its run.** The recorded code hash is 87d650a3…; the current file is 98a6818e…. The double-depletion assessment reports that all 11 one-cell controls reproduced their earlier scores after the extension, which covers this.
- **`zygote_single_cell_pulse.py` was edited at 10:42 today, which matters more.**
  - Its recorded run hash is 135422a9…; the current file is 838ee31c….
  - It is the shared integrator imported by ten studies:
    - `fresh_g_inhibition`, `fresh_lineage_depletion_ligand`, `fresh_neighbor_signal_formation`, `fresh_spatial_cue_score`, `fresh_zero_cue_volume`;
    - `zygote_common_input_memory`, `zygote_partial_sham_ligand`, `zygote_ligand_sensing_off`, `zygote_sham_ligand_replay`, `zygote_single_mother_washout`.
  - All of them ran before the edit, and no reproduction check is reported for it.
  - **Recommendation:** rerun one archived control per dependent study, or version the integrator, so the earlier results stay reproducible.

## Status of the earlier comments

| Comment | Status |
|---|---|
| 1. Partial-sham line chases a saddle | No change. |
| 2. Matching volumes delays the split | Not addressed. |
| 3. Mosaic gap and regulation | Isolation passes, though the result is nearly forced. Early-isolation bias is a smaller effective cue; my forecast held 2 of 3. Compensation, the real regulation test, is weak: only near-saddle intermediates respond, all-or-none, and proportions are rarely restored. |
