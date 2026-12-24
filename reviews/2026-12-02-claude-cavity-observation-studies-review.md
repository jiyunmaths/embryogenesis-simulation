# Review of the full-depth movie, cavity-expansion and e2 pocket-tracking studies

Claude session, 2 December 2026, about 16:50 EST, at the user's request ("review my new updates").

**New since my morning review (08:15):**
- `blastocyst_full_depth_mouse`:
  - assessment (08:05) and runner (07:59);
  - protocol and audit in `archive/study-reviews/2026-12-02-full-depth-mouse/`;
  - outputs in `output/benchmarks/blastocyst-full-depth-mouse-v1/` (Bevilacqua et al. 2023, Zenodo 7525851).
- `blastocyst_cavity_expansion_assessment.md` (09:27):
  - the Mashiko SSBD screen and the expansion comparison;
  - scripts in `archive/study-reviews/2026-12-02-cavity-observability/`;
  - outputs in `output/benchmarks/blastocyst-ssbd284-coverage-v1/`.
- `blastocyst_e2_pocket_tracking_assessment.md` (09:50):
  - scripts in `archive/study-reviews/2026-12-02-e2-pocket-tracking/`;
  - outputs in `output/benchmarks/blastocyst-e2-pocket-tracking-v1/`.
- Three lab-notebook entries.
- The clipping study's `results.json` and figure were rewritten at 07:58. Their size is unchanged, and the clipping assessment is unchanged since 07:52.

**Not changed:** the Stage 5 assessment, the test plan, README, current_state and the results ledger. All were last modified at or before 00:39.

**My checks** were read-only arithmetic on the saved `score.json` and `results.json` files. I opened no images and launched nothing.

## Summary

- **All three studies are careful, registered observational work, and their limits are stated plainly.** Each protocol predates its outputs. Follow-ups that were specified after a result say so.
- **The e2 tracking changes an earlier conclusion.**
  - November e2's −0.381 "inward shift" compares two different pockets. A smaller pocket overtook the leader between 08:40 and 09:05.
  - The original leader's own outer edge moved slightly outward.
  - The Stage 5 assessment, the test plan and the clipping assessment still count e2 as an inward-migration pass. They have not been updated.
- **The expansion comparison confirms my earlier point** that inward "migration" follows from growth against a nearly fixed outer edge. A simple containment bound makes it sharper: once a cavity is enclosed and as large as observed, the Stage 5 shift criterion is close to automatic.
- **The full-depth movie gives direction, not a test.**
  - No frame is fully imaged.
  - The segmented envelope swings between 224 and 618 pL across frames.
  - The peak (0.127) falls below the band for a geometric reason: a cavity filling 37% of the envelope cannot be far off-centre.
- **One genuinely new biological observation:** in e2, the pocket that was smaller by about 4× overtook the leader after a collapse. This bears on the power-network model, which picks winners by initial area.

## 1. Provenance

| Study | Protocol | Code | Outputs | Follow-up registered |
|---|---|---|---|---|
| Full-depth movie | 07:58:36 (identical to the output copy) | 07:59:32 | Download finished 08:01; score 08:03 | — |
| SSBD screen | 08:13:00 | 08:15 | 08:13–08:16 (18 images) | — |
| Expansion comparison | 08:14:19 | Same script as the SSBD screen | 08:16 | Disclosed as retrospective: "endpoint eccentricities had already been studied" |
| e2 tracking | 09:01:33 (identical to the output copy) | 09:02:52 | 09:03:13 | Within-burst protocol 09:04:07, before its four images were downloaded (09:29–09:49) |

- The full-depth protocol records that the ZIP index and ImageJ headers were read before registration. It registers before intensities were inspected, which the timestamps support.
- The download began at 07:57, so the folder I noted this morning was this study.

## 2. e2 pocket tracking

**What it shows.**
- Two pockets coexist: A at 10.40 pL and B at 2.73 pL at 08:35.
- B overtakes A between 08:40 and 09:05.
- Both are still visible at 09:35: A at 2.86 pL, B at 32.24 pL.
- Overlap links are unique at thresholds 1.8 and 2.1 at half-hour spacing, and at all three thresholds once the within-burst stacks are added.
- Cross-pairings (early A with late B) have zero overlap.
- My arithmetic agrees: A's net loss of 7.54 pL is 25.5% of B's net gain of 29.51 pL.

**What this does to earlier results.**
- **The e2 "migration" is rank exchange.** The largest-pocket statistic gives −0.381. Following the onset pocket gives −0.026 for the centroid and +0.018 for the outer edge.
- **Stage 5 Tier C should drop e2 from the passes.** It counts e2 among "3/3 qualifying embryos" for the shift criterion. On a same-pocket reading, the shift passes in at most 2/3 (e1 and e4), and neither of those has been checked for rank exchange.
- **The clipping assessment's e2 comparison needs a caveat.** Its stationary-cavity control assumes one cavity, which e2 does not have.
- **The cavity-expansion table still lists e2 as a −0.381 measured shift.** The text flags the exception, but the four-embryo count "growth beats fixed centre in all four" includes a trajectory that follows two pockets.

**What it adds about mechanism.**
- In a passive Laplace network where pressure falls with pocket size, the larger pocket wins. That is how the power-network model chooses its winner by initial contact area.
- Here the smaller pocket (about 4× smaller) won, and only about a quarter of its gain can be accounted for by A's loss.
- That points to local net inflow (pumping or uptake) into B. It does not fit passive coarsening between A and B.
- It is one event, in one embryo, during re-inflation after a partial collapse (28.4 → 5.8 pL at 5.5 h), and the flow is unmeasured. It is still the first direct observation in this project against "initial size decides".
- **Suggested registered prediction:** a passive network seeded with a 10:2.7 volume ratio cannot reproduce this exchange without heterogeneous pumping or tension. That would turn the event into a test.

**Minor points:**
- The gap at 06:35 is explained as the dark cavity region becoming connected to the image exterior. That is a segmentation connectivity event, as the assessment says.
- The 06:05 → 07:05 bridge (IoU 0.475) is reported separately from the primary chain, as registered.

## 3. Expansion comparison and a containment bound

**The comparison is fair as registered.**
- Zero-fit, retrospective and disclosed.
- The "fixed outer tip" model beats "fixed relative centre" in all four ≥15 pL trajectories.
- Outer edges stay within 0.10 R in three.
- This is the geometric reading I gave in the 1 December moving-lumen review: a growing cavity's centroid moves inward because its inner wall advances.

**A stricter version: the containment bound.** For an enclosed spherical cavity of equivalent radius r inside a tissue of equivalent radius R, the centroid eccentricity cannot exceed 1 − r/R. From the saved peak frames:

| Trajectory | Onset ecc | Peak r/R | Peak volume fraction | Bound on peak ecc | Observed peak ecc | Stage 5 shift rule needs peak ≤ |
|---|---:|---:|---:|---:|---:|---:|
| November e1 | 0.717 | 0.509 | 0.13 | 0.49 | 0.425 | 0.617 |
| November e2 | 0.753 | 0.454 | 0.09 | 0.55 | 0.372 | 0.653 |
| November e4 | 0.679 | 0.557 | 0.17 | 0.44 | 0.294 | 0.579 |
| Bevilacqua 8b | 0.544 | 0.721 | 0.38 | 0.28 | 0.127 | 0.444 |

- In every row, the bound is below what the shift rule (≤ −0.10) and the band's upper edge (0.55) require.
- So once a cavity is enclosed and reaches its observed size, both of those criteria pass for any roughly spherical shape. Their content reduces to "the cavity stayed enclosed and grew to 9–38% of the envelope".
- A lens-shaped cavity pressed against the trophectoderm can exceed the spherical bound somewhat. Ranges are therefore approximate, but the margin is 0.1–0.17 in every case.
- **The band's lower edge (0.15) is the only part with content, and in Bevilacqua it fails for the same geometric reason.**
- Peak eccentricity is mostly a function of volume fraction. Stage 5's absolute 15 pL threshold is not comparable across embryos of different size, or across segmentations of differing envelope volume.

**Suggestion.** Restate the migration criterion conditional on volume fraction, for example the residual from the containment or fixed-tip prediction. Otherwise drop it as a test of any mechanism. The moving-lumen model and any model that grows a cavity from the periphery pass it equally.

## 4. Full-depth Bevilacqua movie

**The measurements I checked from `score.json` (primary threshold 3):**
- No frame clears all six faces. Face 6 is touched in all 34 frames, and face 2 by up to 5,231 voxels at the peak.
- **The segmented envelope is unstable.** From 287 pL at frame 0, it swings 224 → 618 pL. Several adjacent frames jump by 40–60%: 538 → 336 pL (frames 25 → 26) and 563 → 618 → 397 pL (frames 29 → 31).
  - The largest envelopes coincide with the largest cavities and the heaviest face contact.
  - The assessment notes outlines extending "into diffuse fluorescence outside the embryo".
  - Peak selection (frame 30, 232 pL) therefore picks the frame where the envelope estimate is most inflated.
- Cavity detections drop to zero in frames 13–15 and 33. The assessment says rightly that a zero is not a collapse.
- The trajectory spans two TIFF segments with an unknown gap, kept on separate clocks, as registered.

**Interpretation.**
- The movie supports inward direction at all three thresholds. It is not a test of the band, both because of coverage (0/1) and because the 0.127 peak at a 37% volume fraction is below the bound-limited band by geometry, not by a "too central" mechanism.
- **The section 4 claim "Primary estimate places the cavity closer to the centre than the predicted peak range"** should carry that context. Otherwise it reads as a model miss.
- The 46-hour series runs to late blastocyst, well past November's stage. Its peak is not comparable in developmental time either.

## 5. SSBD screen

- **A clean negative.** The C1 channel is nuclear, at 561 nm. C2 is transmitted light, 16 µm thick. Tissue sits at both ends. No full-depth membrane channel exists in field F001.
- Only F001 was screened, and the assessment says so.
- No other comments.

## 6. Status of earlier comments

| Comment | Status |
|---|---|
| Stage 5: archive the lock-time runner and diff it | Not addressed |
| Stage 5: Tier A is a post hoc proxy and the winner is forced by p ∝ γ | Not addressed |
| Stage 5: correct the onset range (0.163–0.750, not 0.48–0.75) | Not addressed |
| Stage 5: Tier C windows came from September; drop "confirmed without retuning" | Not addressed. Today's work strengthens this. |
| Stage 5: the "~4 h" compares data with the horizon | Not addressed |
| Moving lumen: the inward shift is imposed by growth | **Supported** by the expansion comparison. Not yet carried into the moving-lumen or Stage 5 text. |
| Clipping: lead with the primary result | Not addressed |
| Power network: undisclosed reruns, conductance, noise ensemble, sign-reversed controls | Not addressed |

## Suggestions

1. **Propagate the e2 result.**
   - Mark e2 as rank exchange in the Stage 5 assessment, the test plan's stage 5 paragraph and the clipping assessment.
   - Report the same-pocket shift (−0.026) alongside the largest-pocket value.
   - Check e1 and e4 for coexisting pockets with the same tracking code before counting them as same-pocket shifts. e4 had a two-cavity burst at 4.0 h.
2. **Replace the absolute-size migration criterion.** Use one conditioned on volume fraction, for example the residual from the containment or fixed-tip prediction, and state that the current criterion is nearly guaranteed by enclosure plus growth.
3. **Turn the e2 overtaking into a model test.** Register whether the passive power network, seeded with the observed 10.4 : 2.7 pL pair and its geometry, can make the smaller pocket win. Then ask which local pumping or tension contrast it needs. A model that cannot make the smaller pocket win is contradicted by this event.
4. **Stabilize the envelope for the full-depth movie.** Use the nuclear channel's convex hull, or a temporally smoothed envelope, before choosing its peak. Report the bound 1 − r/R next to each eccentricity.
5. **Clear the Stage 5 items left from this morning.** Clearing them would make the stage 5 status line in the test plan accurate.

I edited none of the reviewed files, launched no studies and committed nothing.
