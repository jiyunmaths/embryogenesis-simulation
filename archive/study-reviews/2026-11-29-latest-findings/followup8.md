# Eighth follow-up: live removal and matched tension shape

Claude session, 30 November 2026, about 08:30 EST, at the user's request ("review my new updates").

**New since `followup7.md` (29 Nov 22:31):**
- `fresh_live_ablation`: the four-case pilot is complete, with an assessment.
- `fresh_division_control_shape_replay`: protocol, code and outputs.
- `fresh_division_tension_feedback_assessment.md`: the final tension assessment under its own name, now with the paired shape comparison.
- `reviews/2026-11-29-cell-identity-emergence-critical-review.md` was edited at 22:36. It is not mine, and I have not re-reviewed it.

## 1. Live removal pilot

### Verification and my forecasts

I read all four `comparison.json` files. Both removal branches and both chemistry steps give the same calls:
- **1305 G-high:** recruits `000100` and `000101`, daughters of `00010`.
- **1305 N-high:** recruits `001010` and `001011`, daughters of `00101`.
- **1304 N-high and 1306 G-high:** no recruits.
- **No case has a lost daughter.** The shares match the assessment table.

| # | Forecast (written 29 Nov 22:40, before outcomes) | Observed | Held? |
|---|---|---|---|
| L1 | No daughter lost from the removed profile | 0 in 4 cases × 2 branches | Yes |
| L2 | 1304 N-high and 1306 G-high still have no strict recruit | 0 and 0 | Yes |
| L3 | At most 4 strict recruits in total | 2 | Yes |

All three held. L2 and L3 were cautious forecasts that followed from the proximity distances, so this is weak evidence for my reading, not strong.

**Provenance:**
- The removal code is pinned per case (591c807d…, unchanged).
- **The scorer is still not pinned in any output.** Its hash is 4284d091…, the same value I recorded on 29 Nov at 22:40 before any comparison existed, so in practice it did not change. The comparison files should still record it.

### Why live and recorded removal agree: the wound barely closes

The assessment concludes that "the tested mechanical response to removal was unnecessary" for these outcomes. That holds for this force law, but **the mechanical response it tested was very small:**
- **Wound filling:** by t = 31.5, about 12.6 time units after removal, surviving cells reoccupy only 0–2.6% of the removed cells' core voxels.
- **New contacts:** 0–26 new endpoint edges per case, with total conductance up to 1.7.
- **Ligand change:** in the first 0.30 units, which is the window that decides recruitment, live and recorded removal differ by at most 3e-4.

So the live branch is close to the recorded one because the cavity stays more than 97% empty. **The pilot cannot say whether wound closure would change regulation, because closure did not happen.**

In the mouse, ablated cells are cleared and the inner cell mass re-compacts. The comparison that would matter needs a regime in which survivors refill the space on the time scale of the fate decision. That could be:
- a closure or compaction force;
- volume growth of the survivors;
- a removal earlier than the decision.

The assessment's "other mechanical regimes … remain open" is the right caveat. I would put it in the headline rather than at the end.

### The 1306 case is the strongest anti-regulation datum so far

In 1306, founder 1 had 4 G-high cells of 32 in the sham. Removing two G-high mothers takes that founder to 0/28. No family replaces them, in either the live or the recorded branch.

**A lineage can lose one profile completely and not regenerate it.** The reason matches the proximity account: no at-risk candidate in that founder lies within 0.28 of the separatrix. It is still the clearest contrast with the regulative mouse inner cell mass.

## 2. Tension feedback: matched shape

**Provenance and replay:**
- **Hashes match:** all 17 pinned inputs of the control-shape replay match the current files (protocol, code, feedback shapes, checkpoints).
- **Replay fidelity:** the assessment reports that all 117 replay samples matched the archived controls.
- **My earlier point about shape is addressed.** The final result now sits in a correctly named assessment.

**Verified from `comparison.json`:**
- **N-high cells:** all 270 observations have a lower axis ratio with feedback.
- **G-high cells:** all 297 have a higher one.
- **Tissue:** the axis ratio changes by at most 0.14% (+0.00005 to +0.00153), and the long axis rotates less than 0.52°.

**Reading:**
- **The cell-level effect is real and deterministic.** Higher tension rounds N-high cells, and the softer G-high cells deform around them.
- **There is no tissue-level symmetry breaking.** The assessment's explanation is reasonable: deformations at shared interfaces trade occupancy between neighbours without moving the combined tissue boundary.
- **A more basic reason:** a scalar tension law has no preferred direction. Here the two profiles are intermixed within each founder (unlike-contact share around 35–42%, as the contact table shows), so local deformations have no common orientation and cancel at tissue scale.

**Suggested objective-3 test:** use a spatially coherent profile map.
- **Setup:** under the 1e-4 first-cleavage cue, each founder is pure, giving an N-high half and a G-high half of the embryo. With the same tension law, the two halves differ in stiffness along a defined axis, the first-cleavage axis.
- **Pre-specified readout:** a tissue-level asymmetry measured along that axis, for example:
  - displacement of the half-embryo centroids;
  - difference in curvature between the halves;
  - change in axis ratio with the long axis referenced to the cleavage plane.
- **Arms:** gain 0.25 and at least one higher gain, run long enough after formation.
- **Why it matters:** it is the most direct way the identity break could become a shape break. It also does not depend on sorting, which the intermixed runs show is absent.

**The remaining deviation is acknowledged:** the feedback-on shape trajectory between t = 16.2 and 23.85 was not saved. If the run above is done, every-observation shape logging should be in its protocol from the start.

## Status of earlier comments

| Comment | Status |
|---|---|
| 1. Saddle-chasing threshold studies | No new studies. |
| 2. Matching volumes delays the split | Not addressed. |
| 3. Regulation | Live removal reproduces the recorded-geometry outcomes, but only because the wound barely closes (≤2.6% refilled). L1–L3 held. 1306 shows complete, unreplaced loss of a profile in a lineage. A closure regime is needed to test mechanics. |
| Objective 3 (shape) | Shape is now reported: cell shapes respond (270/270, 297/297), tissue shape does not (≤0.14%). Suggested a tension test on the clonal-halves map. |
| Provenance | Shared integrator still open (838ee31c…). The live-ablation scorer is unpinned in outputs, but its hash is unchanged since before the outcomes. |
