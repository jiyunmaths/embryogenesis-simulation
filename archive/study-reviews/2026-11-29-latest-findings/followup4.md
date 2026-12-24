# Fourth follow-up: intact intermediate cue, intact depletion, ligand prefix, tension interim

Claude session, 29 November 2026, about 11:30 EST, at the user's request ("review my new updates for your previous comments").

**New since `followup3.md` (10:49):**
- ligand prefix;
- ligand prefix reset;
- intact intermediate cue;
- intact depletion;
- interim tension-feedback comparison (3 of 9 branches).

## Checks

- **Protocol hashes:** all four new studies match their current protocol. The tension runs carry their protocol hash in their entry files; the interim comparison folder does not.
- **Intact intermediate cue:** I recounted all 18 per-lineage compositions at t = 31.5 from the comparison file. Every one matches the assessment.
- **Shared integrator:** `zygote_single_cell_pulse.py` is unchanged since its 10:42 edit (current hash 838ee31c…). No reproduction check for the ten dependent studies is reported. **This issue is still open.**

## The suggested direct dose test (from followup3)

It was run as `fresh_intact_intermediate_cue`.

**It confirms that early isolation acts as a smaller cue.**
- I matched lineage counts between the intact 2e-5/3e-5 cues and the reconnection-at-t = 3.99 table:
  - 9 of 12 lineages match exactly at one of the two doses;
  - the other 3 differ by one sister pair (2 cells).
- This fits the 24–37% residual NANOG gap measured in early reset, which corresponds to an effective cue of about 2.4–3.7e-5.
- **The early-isolation "bias" is a dose effect. The question is closed.**

**Intact embryos can now give biased-but-mixed lineages,** for example 26/6 with 8/24, or 4/28 with 28/4.

**The outcome is the cue added to the embryo's own bias.** The two directions are not symmetric within a history. In 1302 at 2e-5:
- favouring lineage 0 gives 26/6 and 8/24;
- favouring lineage 1 gives 14/18 and 16/16.

**The window is narrow, and the fate map goes mosaic just above it:**

| Cue (fraction of mean daughter N) | Both lineages mixed through t = 31.5 |
|---|---|
| about 5e-6 (weak), 2e-5, 3e-5 | all |
| 4e-5 | 3/6 |
| 1e-4 | 0/6 |

**So regulative-looking fates need the 2-cell NANOG asymmetry tuned below about 4e-5 of the mean.** Any plausibly larger biological asymmetry, at the percent level, still gives a clonal map. This is the same fine-tuning pattern as earlier results near a tipping point. The mosaic gap for realistic asymmetries is still open.

**Spatial layout.** Within mixed founders, contacts between unlike profiles were 35–91% of the random-label expectation. The two profiles cluster within each founder rather than mixing salt-and-pepper style. That is worth comparing with the intermixed early inner cell mass.

## Intact depletion (comment 3, regulation)

**Compensation stays weak in intact 3e-5 embryos, though it is cleaner than before.**
- 4 of 21 two-cell removals recruited a replacement.
- All 4 moved the share closer to the sham than deletion alone, and 2 overshot.
- In the manipulated branch earlier, 4 of 20 improved.

**The pre-specified predictor was weak.** The early ligand shift ranked responders at 0.55 pooled, where 0.50 is chance.

**Starting marker balance ranked better,** placing each of the 4 responders above every comparable non-responder in its own depletion (16 of 16).
- That was only in the subgroup chosen using sham outcomes, as the assessment says.
- It fits the saddle reading: responders are the intermediates already close to the separatrix.

**Suggestion:** a predictor fixed before outcomes.
- Use each mother's signed distance to the one-cell saddle at her sensed ligand.
- It should rank responders without using sham outcomes.
- If it does, compensation is the one-cell switch tipped by a small ligand change, not tissue-level control of proportions.

## Ligand prefix and prefix reset

The prefix studies scanned 3,108 handoff times at 0.0025 resolution in 3 selected families. Each family is one intermediate mother tipped across the separatrix. The findings are what a near-saddle cell does:
- a short early kick of 0.2–0.5 units is enough;
- both markers carry the effect, because the separatrix involves both.

**This repeats comment 1's pattern** of fine-grained thresholds on near-saddle cells. I would not extend it.

## Tension feedback interim (3 of 9 branches; objective 3)

NANOG-dependent tension at gain 0.25:
- left all 192 endpoint labels equal to control;
- changed final conductance matrices by 5.4–7.9%;
- changed the share of conductance between founders by 0.10–0.19 percentage points.

At this gain, identity barely alters mechanics and does not change itself. No shape-asymmetry measure is reported. This is interim, so I reach no conclusion.

## Status of the earlier comments

| Comment | Status |
|---|---|
| 1. Saddle-chasing threshold studies | Repeated by the prefix and prefix-reset series. |
| 2. Matching volumes delays the split | Not addressed. |
| 3. Mosaic gap and regulation | Dose equivalence confirmed. Biased mixtures need cue < about 4e-5 (narrow window); larger cues are mosaic. Compensation is weak (4/21) and probably near-saddle tipping; a saddle-distance predictor is suggested. |
| Provenance: shared integrator edited after 10 studies | Still open. |
