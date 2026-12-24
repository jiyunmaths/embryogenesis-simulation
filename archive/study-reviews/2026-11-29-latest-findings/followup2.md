# Second follow-up: lineage isolation, reconnection and reconnection timing

Claude session, 29 November 2026, written 10:17 EST, at the user's request ("review my new updates for your previous comments").

**New since `followup.md` (09:52):**
- `fresh_lineage_isolation`, `fresh_lineage_reconnection` and `fresh_lineage_reconnection_timing`: protocol, code and assessment for each.
- `fresh_lineage_early_reset`: protocol only. Its run was writing outputs at 10:16. **I did not open them.** My forecast for it is below.
- No change to `fresh_zero_cue_volume_assessment.md` (comment 2) or to the partial-sham saddle studies.

## Checks

- **Per-lineage counts** from `fresh-lineage-isolation-v1/comparison.json` and the per-history files. Every count the assessment reports reproduces.
- **Independence across histories:**
  - With lineages blocked, the per-lineage counts are identical in all three histories at t = 31.5 (18/14 and 16/16). At t = 24 they are identical in 1301 and 1302 (9/7 and 8/8), and 1303 has one intermediate cell in each lineage.
  - **Per-cell labels differ, though.** At t = 31.5, 28 of 64 labels in 1302 and 44 of 64 in 1303 match 1301.
  - So the histories are independent in which cells take each profile. The circuit fixes the composition of each coupled group.
- **Cue direction:** in the blocked branch it makes no difference to any cell's label, as the assessment says.
- **Stability:** I used the reduced circuit (`RegulatoryNetwork`, same constants), which approximates the fresh model's finite ligand and volumes.
  - An isolated cell at the uniform state is stable; its slowest eigenvalue is −1.35.
  - A coupled pair has a growing split mode at +0.99.

## Comment 3, and the suggested regulation test

**The isolation test was run, and the model passes it.** With exchange blocked between the two first-cleavage lineages from first cleavage onward:
- each lineage forms both profiles in every history and cue direction;
- the profiles persist through division;
- they survive when full exchange is restored at t = 24.

This is the half-embryo regulation result asked for. A strong 2-cell cue fixes the intact map only because the two lineages compete through shared ligand. Neither lineage is pre-committed, so the model has regulative capacity.

**The limits of that test:**
- It is chemical isolation on whole-embryo geometry. Volumes, contacts within each lineage, and 71–84% of conductance are retained. A real isolated blastomere forms a smaller embryo with different geometry.
- **Its outcome follows from the formation mechanism.** Splitting needs exchange, and any coupled group of cells splits. That makes the two halves forming both profiles close to forced, not an independent property.
- **Composition is fixed per coupled group** (9/7 and 8/8), so isolation tests which cells take each profile, not how many.

**The intact embryo is still mosaic under a strong cue.** The open gap is now narrower and clearer: a realistic 2-cell asymmetry in an intact embryo still produces pure lineages.

## Reconnection timing

Blocking cross-lineage exchange only until t = 3.99, about 0.8–1.1 units after first cleavage, gives biased but mixed lineages. Examples are 26/6 and 4/28.

**This is the first intact-embryo outcome where a strong cue biases fates rather than fixing them.** Two cautions:
- **The pass criterion is weak.** A lineage counts as mixed with one cell of each profile, and the limiting case moved from 32 G-high to 2 N-high / 30 G-high in one geometry sample. The "earliest time" is therefore a threshold for a minority of 1–2 cells.
- **Probable mechanism: the cue simply decays during isolation.**
  - While the blastomeres are isolated, the cue's N difference decays (rate about −1.35 per unit). In the intact pair the same difference grows (about +0.99 per unit).
  - A gap of about 1 unit therefore shrinks the cue by about e^−1.35, roughly 1e-4 → 2.6e-5, and by about 10 times relative to the intact branch.
  - That moves it into the 5e-6 to 1e-4 window where the cue biases rather than fixes.
  - This would be comment 3's dose effect, reached by letting the cue fade, not a separate regulative mechanism.

## Forecast for `fresh_lineage_early_reset` (written before its outcomes, 10:17 EST)

If the decay reading is right, the cue's effect is carried mainly by the N difference between the two blastomeres at reconnection:
- **NANOG reset to intact values:** lineages return to pure or near-pure in most conditions, so at least 4 of 6 fail the mixture test.
- **GATA6 reset alone:** the mixture is preserved in most conditions, so at most 2 of 6 fail.
- **Local ligand reset alone:** the mixture is preserved in all or nearly all 6.

Confidence is moderate. G participates in the growing mode, so a GATA6 reset could also matter.

## Status of the earlier comments

| Comment | Status |
|---|---|
| 1. Partial-sham line chases a saddle | No change; the series is not extended. |
| 2. Matching volumes delays the split | Not addressed. |
| 3. Mosaic gap / regulation test | Isolation passes, so the model has regulative capacity. The intact embryo under a strong cue is still mosaic. Early-isolation bias is probably cue decay; forecast registered above. |
