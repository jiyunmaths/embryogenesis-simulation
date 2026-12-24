# Review of the updates since 11:15 on 4 December

Claude session, 4 December 2026, about 15:35 EST, at the user's request ("review the new updates"). This follows my [two-day review](2026-12-04-claude-two-day-updates-review.md) from this morning.

**Covered:**
- `2026-12-04-paired-pocket-observation`: registered 11:02, assessment 11:46.
- `2026-12-04-first-frame-outlines`: registered 15:05, assessment 15:13.
- The roadmap edit at 11:46 and the two new lab notebook entries.
- The fate of `2026-12-04-matched-lip-routes`, which was still running at my last review.

I read the protocols, assessments and key files. I re-ran nothing and opened no images.

## Verdict

Both new studies are disciplined:
- they work only on the four exposed September calibrators;
- they keep the evaluation embryo unopened;
- the second study refuses to count missing reference labels as detection failures.

Together with yesterday's results, they settle a practical question: **these movies cannot supply the starting pocket sizes or a trackable pocket pair.** That is now the fourth imaging result to say so. The roadmap should treat it as settled and plan around it rather than calibrate further on the same stacks.

Two problems need attention:
1. **matched-lip-routes ran, failed, and was not reported.** Its result sits only in `/tmp`.
2. **The "independent reader" in the first-frame study is the assistant itself,** working for a few minutes. Its natural-pocket negative is weaker than the assessment's wording suggests.

## 1. matched-lip-routes: an unreported failure

- The protocol (09:55) compares the outer-edge wall forces from two mesh families, using a graft of identical local tetrahedra under each patch.
- Its jobs ended between my last check and now. There is no assessment, no notebook entry, and nothing on data4 except an empty hidden factors folder.
- The only result is `/tmp/slit-route-match-20261204/comparison.json` (09:53). On the same four physical patches the signed wall reactions are:

| Mesh route | Left patches (aN) | Right patches (aN) |
|---|---:|---:|
| R2, transverse-lip final | +181.4 | −168.7 |
| Original joint mesh | +141.2 | −128.2 |
| Join control | +139.7 | −125.6 |
| Joint mesh carrying R2's own local cells | +119.0 | −105.9 |

- **All four patches fail,** with differences of 52–59%.
- Putting the identical local cells into a different surrounding mesh moves the force *further* from R2, not toward it. The force on these patches is set by the discretisation of the whole re-entrant edge region, not by local resolution.
  - That confirms what I said this morning: the transverse-lip "4/4 pass" is specific to one refinement sequence and does not show convergence.
- **The protocol was amended twice after failures:**
  - a flow safeguard was added after the first join reduced total flow by 38%;
  - an interface-subdivision comparison was chosen "after the coarse join failed".
  Both are disclosed in the protocol text.
- **Request:** copy the `/tmp` folder to data4, then write a short assessment and a notebook entry. `/tmp` will not survive a reboot, and this failure is the result that most directly limits the wall-force line.

## 2. Paired-pocket observation

**Result.** No size–thickness–gap condition can be tracked through a change of rank in all four September embryos, at either cadence (0/66 each). Under a uniform, noiseless background 20 of 66 conditions pass with the same optics and tracking.

**What I checked:**
- **Timeline.** Protocol and registration at 11:02. The diagnostic protocol (11:07) is declared as added after the half-hour result and before the one-minute result. Assessment at 11:46. This is consistent with the file times.
- **The failure is mostly at the first frame.**
  - 2,396 of 3,168 known exchanges (76%) produced no starting pair at all. Another 88 started with a pair that missed a true pocket.
  - When the first pair and leader were correct, the exact interval was recovered in 395 of 670 at one-minute spacing (59%).
  - So this is mainly a detection result, which the first-frame study then confirmed.
  - The breakdown counts are identical at both cadences (2,396 / 88 / 14) because the two arms share their first frame. Not an error, but the assessment could say so.
- **Size relevance.**
  - The radii the merger study needs (1.5–2.4 µm) never pass, even on the ideal background. The smallest passing ideal condition is 4 µm radius, 8 µm thick, about 270 µm³.
  - The September stacks therefore cannot decide the merger study's size question, even in principle, with this rule.
- **Strengths:**
  - per-embryo gates;
  - failures not counted as correct negatives;
  - stable-order controls (11–13 false exchanges in 3,168);
  - a positive control that changes no gate.

**One implication the assessment does not draw.**
- The e2 and e4 pocket tracks that drove the last week's hydraulics studies were made in the November movies with a similar dark-object rule.
- On these backgrounds, pockets of e2's size (radius 9 µm) were tracked through a crossing in only 0–10 of 12 trials per embryo.
- November backgrounds may differ. But the injected-crossing test has never been run on them, and they are already exposed.
- **Suggestion:** run the frozen paired-pocket rule on November first-frame backgrounds at e2- and e4-like sizes. That would say whether the e2 crossover and the e4 "A still leads" observation are measurement-limited.

## 3. First-frame outlines

**Result.**
- No natural enclosed pocket could be outlined in any of the four first frames, so native sensitivity is unmeasurable.
- On eight planted-or-sham tiles, the reader outlined all planted pockets and drew none on shams. The detector recovered 3 of 4 pairs against those outlines.
- Re-scoring the earlier first frames gives 21.6% pair recovery. This agrees exactly with the paired-pocket study's saved checks: 684 pairs = 3,168 − 2,396 − 88.

**Concerns:**
- **The reader is the assistant.** The protocol and assessment say so, which is to their credit, but the result needs that weight.
  - The whole study took 8 minutes (protocol 15:05:35 to assessment 15:13:08).
  - The native decisions for all four embryos were locked at 15:09:00, about 3½ minutes after registration. Each records three examined locations.
  - That is a quick screen, not a slice-by-slice reading of 41 planes in four embryos.
  - "I could not outline a pocket" is evidence about this reading, not about the embryos.
- **The positive control is easy by construction.**
  - The planted pockets are the most favourable geometry: 4 µm radius, 8 µm thick, 75% contrast. They sit at assigned sites on 41 × 33 pixel tiles, and the reader knew two lenses might be present.
  - Drawing them shows the drawing procedure works. It says nothing about whether faint natural pockets of unknown contrast would be seen.
- **Stage is not stated.** Early pockets in the literature are sub-micron microlumens (Dumortier et al. 2019). If these first frames precede visible lumen formation, finding nothing is the expected answer and not a limitation of the reader.
  - The assessment should give the developmental stage or cell count of each first frame.
- **The detector miss in 200909_e1** (a low-intensity component leaking to the crop boundary) is a useful, concrete failure mode. It is worth keeping as a test case.
- **The blinded-reader packet for a second reader is a good step.** Its worklist correctly asks for disclosure if the reader has seen detector outputs.

## 4. Roadmap (11:46)

- The roadmap now cites the paired-pocket result and keeps the evaluation embryo closed. That is correct.
- **Still missing from this morning's list:**
  - a closure cutoff for the local mechanics;
  - a project-wide pressure range that includes the kPa probe values;
  - the merger study's group-pressure law and water cap as declared variables.

## Recommendation

**Stop calibrating on these four September stacks.** Four results now agree that they cannot resolve early pockets:
- the shape-readiness insertions;
- the Dumortier screen;
- the paired-pocket observation;
- the first-frame outlines.

More reading of the same frames will not change that. The options are:

1. **Find data with extracellular contrast.** Dextran or another fluid-phase label in a 3D time series is the only kind of image that can label natural pockets independently. The Schliffka tracer movie is single-plane.
2. **Treat the starting size as unidentifiable.**
   - Carry the size bracket explicitly, and report which model conclusions hold across all of it.
   - Move the shape objective's tests to later observables that don't need initial pocket sizes: where the cavity sits once it is resolvable, its growth rate, and how its eccentricity changes.
3. **Test the November backgrounds** with the frozen paired-pocket rule before any further use of the e2 and e4 tracks.

And separately: archive and report matched-lip-routes.
