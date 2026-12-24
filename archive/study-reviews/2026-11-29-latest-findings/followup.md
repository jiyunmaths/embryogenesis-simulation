# Follow-up: new studies responding to the 29 November review

Claude session, 29 November 2026 (~10:00), at the user's request ("review my new updates for your previous comments").

**New work:** 11 assessments written between 08:38 and 09:49 on 29 November, after my `review.md` (08:09).
- **Partial-sham series (7):** two-variable replay, terminal hold, terminal dose, terminal duration, pulse strength, matched exposure, matched threshold.
- **Neighbour-signal series (4):** formation, switchback, earliest return, marker reset.

**Still running:** tension feedback; not reviewed.

**What I checked:**
- protocol hashes;
- a one-cell basin check (`basin_check.py` / `.txt`);
- lineage counts recomputed from `fresh-neighbor-signal-formation-v1/comparison.json`.

## Provenance

- **10 of 11 studies carry the current protocol hash.**
- **Matched exposure has no protocol file;** its assessment links only the archived comparison.

## Comment 1: the memory battery is the one-cell switch, and the 45.6% cutoff is near the fold

**Response:** the partial-sham series.

**My fold reading was right about the level but wrong about the mechanism, and the series corrects it.**
- The two-variable replay reproduces every family outcome at 45.5% and 45.6%.
- The minimum ligand the critical daughters sensed was 2.083–2.099, right at the fold (2.088).
- But one daughter exits while always above the fold, and another survives a dip below it.
- **The cutoff is set by which side of the saddle the cell's trajectory reaches, not by the G-high equilibrium disappearing.** I accept the correction.

**The series also corrects the claim that "45.6% sustains G-high."**
- That holds only through t = 36. Holding the t = 36 inputs, 3 of 64 daughters settle N-high.
- The ligand needed for every daughter to settle G-high is 50.73–51.01%.

**The point of comment 1 stands, and the series supports it more strongly.**
- The two-variable, one-cell circuit accounts for every outcome once the ligand and volume histories are given.
- Using only the fixed-volume one-cell equations and the states typed from the assessments (ligand 2.11326), I reproduce all four reported basin outcomes:
  - duration 13.37 → N-high, 13.38 → G-high;
  - matched 52% → N-high, 55% → G-high.
- **The deciding states lie within about 0.01 of the saddle** (N = 0.769 against 0.778–0.856).

**New concern: the last five studies measure distance to a saddle, mostly numerical spread.** These are terminal dose, duration, pulse strength, matched exposure and matched threshold.
- Each is set by one daughter, `100011`, in one tissue, at fixed volume.
- **Its threshold changes a lot across numerical versions of the same tissue:**
  - duration: 3.91–13.38 units, a factor of 3.4;
  - dose: 50.71–51.01%;
  - matched strength: 53.10–54.69%.
- **The "common" thresholds are set by the worst numerical variant,** the fine-mechanics, primary-step, reduced start. So they mostly measure numerical spread near the saddle, not tissue behaviour.
- **The qualitative findings are generic properties of a bistable switch near a saddle:** dose trades against duration, and equal integrated exposure gives unequal outcomes.
- **Recommendation:** close this line. Report the outcome as "within about 0.01 of the separatrix, so the threshold is not robust to numerics" rather than as 0.001-point thresholds.

## Comment 2: matching volumes delays the split rather than preventing it

**No study or document change addresses this.**
- `fresh_zero_cue_volume_assessment.md` is unchanged and still says matching "prevented the split".
- The new neighbour assessment words its own isolated-exchange result correctly: "prevented the population split by t = 24".

## Comment 3: the weak-cue bias is a dose effect, so the mosaic gap is open

**Response:** the neighbour-signal series. **It confirms the comment, and adds new facts.**

**1e-4 transfers in 1301–1303 give pure 16:0 lineages** in native, pooled and crossed-input arms in all three histories, reversing with sign (I recounted this). That is the clonal map predicted from the 1201–1203 ladder.

**Neighbour input can redirect individual cells, but only a few.**
- With zero or weak cue, swapping a cell's incoming neighbour signal for its partner's reverses 20 of 288 cells (7%).
- It reverses none under the strong cue.

**The redirected profiles persist:**
- through division under restored native signalling (20/20);
- even after a return as early as t = 21.39.

**NANOG carries the outcome in intermediate mothers.** Resetting NANOG removes it 8/8; resetting GATA6 removes it in only 4/8. This is expected because, at fixed ligand, the saddle separates states mainly along N.

**Removing intercellular exchange leaves every cell intermediate at t = 24, even with the strong cue.** Formation needs exchange, so it is a tissue-level instability; isolated cells do not amplify the cue by t = 24.

**Even with zero cue, the map is mostly lineage-biased.** Each first lineage is about 12:4 (4:12, 12:4, 11:4, 12:4), so about 75% of cells' fates can be predicted from their 2-cell ancestor.

**What this does and does not show.**
- These tests show that cells respond to neighbour signal.
- They do not show regulation, meaning compensation: a cell's fate depending on what its neighbours became.
- The swap gives a recipient another cell's input history, but the population still splits about 16:16 and lineages stay pure under the strong cue.

**Suggested discriminating test:** isolate one first-cleavage lineage with the strong cue, as in mouse 2-cell blastomere isolation.
- With the strong cue that lineage is all N-high in the whole embryo.
- If its 16 descendants alone, exchanging only with each other, form both profiles, that is regulation.
- If they stay all N-high or all intermediate, the model is mosaic.

## Summary

| Comment | Status |
|---|---|
| 1. Battery = one-cell switch; cutoff ≈ fold | Mechanism corrected (saddle basin, not fold). The one-cell account is strengthened; "45.6% sustains G-high" is now finite-window only. The last five studies chase a saddle. |
| 2. Matching volumes delays the split | Not addressed. |
| 3. Weak-cue bias is a dose effect; mosaic gap open | Confirmed: strong cue gives pure lineages that neighbour input cannot break. Neighbour sensitivity shown, regulation not tested. |
