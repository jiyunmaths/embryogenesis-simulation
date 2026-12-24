# Review of the shape-objective roadmap

Claude session, 3 December 2026, about 20:45 EST, at the user's request. Reviewed file: [`docs/blastocyst_shape_roadmap.md`](../docs/blastocyst_shape_roadmap.md) (modified 20:30:23 EST). I also checked the study it builds on, [the pocket-merger study](../archive/study-reviews/2026-12-03-pocket-merger/assessment.md), against its own protocol, tables and readouts. I ran no model and opened no images.

## Verdict

The roadmap is well ordered: local physics first, then the starting-size measurement, the 64-cell tissue, a symmetric zygote, and a held-out prediction. Its controls are the right ones: no-pump, drainage-only, exact symmetry, rotation against the mesh, and a matched draw of eligible contacts. It also keeps the earlier lessons: carry failures in the denominator, and don't treat a change of leader as movement.

Its premise is weaker than it says. The merger study does not identify "the physical bottleneck". It shows that a lens-connectivity rule percolates once the pockets fill enough of the tissue. The passing runs fill about half the embryo with pockets that stick out of it. Three changes would make the plan sound:

- **Put step 2 before step 1.** The starting pocket size decides the merger outcome.
- **Name the solver for steps 1 and 3 and qualify it** before any tissue-scale work.
- **Make the stall cap and the pressure and adhesion inputs explicit variables, with sources.** As written, both the merger outcome and any junction opening are largely set by inputs, not found.

## What I checked

- **Event table (step 1).** All seven touch times match the merger study's uniform-supply, 1%-water, 60° rows under the 6.67 min/unit clock. For example, 1301: 0.3622 units = 2.41 min; 1305: 1.297 units = 8.65 min.
  - The roadmap omits that these rows used **13× pressure-limited pumping**. Without it, the selection rule cannot be reproduced.
- **Merger summary.** The quoted medians (0.35% → 18.59% uniform; 1.70% → 20.10% variable) and the 7/7 and 6/7 passes at the largest footprint match the merger tables.
- **Merger timeline.** Protocol 20:16, registration 20:17:51, cases by 20:20, assessment 20:22.
  - The protocol was frozen before outcomes but has **no forecasts**.
  - The containment check (lobes outside the hull) was **added after the cases** (`containment.py` 20:20). The assessment reports it separately, which is fair.
  - No independent audit exists. The roadmap builds on this study about eight minutes after it finished.

## Main issues

### 1. The merger result is a percolation threshold set by inputs, not a found bottleneck

- **Total water is fixed in advance.** With 13× pumping and the 16-fold water limit, total water reaches 14.5–15.8 times its start in every arm, merger or not, and is already there by T = 36 (merger readouts: inventory ratio 14.45–15.74 at T = 36, 14.50–15.78 at T = 90).
  - At 1% starting water, the pockets end at 14–19% of the envelope.
  - At the 2.36 µm footprint (3.5% start), they end near 50%.
  - So whether lenses percolate is decided by the starting fraction times a 16-fold cap. I chose that cap in the contact-opening study **only because it was the one condition that worked**, and said so there. The roadmap carries it forward silently.
- **The passing runs are not cavities.** At first dominance the leading group has 133–189 lobes, holds 53–57% of the envelope volume, and has 13–30 lobes outside the hull. A cavity at onset is small and on one side. This is a sponge filling the embryo.
- **The outcome swings between two adjacent size proxies.** Median 10-hour share is 20.7% at 1.63 µm and 98.6% at 2.36 µm. Both proxies are later cross-sections of unknown orientation (Dumortier Fig. 1B at 260 and 320 min).
- **Recommendations:**
  - Report percolation against the lens fill fraction (footprint over edge spacing).
  - Add the stall cap as a declared variable in step 3, with the fill fraction at onset as an outcome compared with images.
  - Reword "identified the physical bottleneck" to something like "showed that connectivity concentrates water only above a footprint threshold that the inputs do not fix".

### 2. Step 2 should gate step 1, not run in parallel

- The step 1 events are chosen under one size convention: 1% water at 60°. Under the other conventions the first new touch is a different event; in 1301 it falls at 0.81 min, not 2.41 min.
- The touches come 0.2–8.7 minutes after the start. 1303 touches after **13 seconds** of model time, and 1–6 pairs already touch at initialisation. So the "first new connection" is a property of the assigned starting sizes, not of growth.
- 1306's second contact already belongs to a group at the start, as the roadmap notes.
- **Recommendation:** run step 2 first, or at least pick events that stay first-to-touch across the measured size and angle bracket. A pair that only touches under one assumed size can't qualify a contact law for all seven tissues.

### 3. Step 2 needs a resolution target, and may not meet it

- The outcome flips between footprint radii of 1.6 and 2.4 µm. Step 2 must resolve that difference in pockets that are a few microns across. The angle matters too: 45°, 60° and 90° give 36%, 20% and 8% at the same volume.
- Typical light-sheet z-spacing is at or above the size of these pockets. The roadmap allows for "unobservable", which is honest. It should state in advance:
  - the required precision (footprint radius to ±0.4 µm, depth to a stated tolerance);
  - which stacks are candidates;
  - what the plan does if none meets it.
- **Exposed embryos.** November `201123_*` (unblinded by Stage 5), e2, e4 and 200909_e1 (already used to set the radius) are all exposed. The roadmap should list the calibration embryos and the reserved embryo for step 5 by name now. As far as I know, no unused stage-matched 3D stack has yet been identified. If none exists, step 5 has no target.

### 4. The opening law is decided by inputs unless pressure and adhesion get independent sources

- In the junction-opening work, peeling happens if and only if p > √(2W/ΔC), which is 18 Pa with the declared values (my 3 Dec updates review).
- The pressures used elsewhere are 10–1,000 Pa: my conductance bracket, and Chan et al.'s about 700 Pa at mid-blastocyst.
- **Most of that range is above threshold,** so "an aperture opens" is close to forced.
- Step 1 says to vary adhesion and pressure "within declared independent bounds" but names none. **Recommendation:** cite sources for adhesion energy, cortical tension and prestress before registration, and report what fraction of the bounded box opens.

### 5. No solver is named for steps 1 and 3

- Step 1 needs:
  - moving walls at a three-cell edge;
  - a fluid neck;
  - conservation of each cell's volume;
  - an exterior seal.
- Step 3 needs that across 64 cells with a deformable outer surface. Earlier attempts at this scale did not qualify:
  - the 64-cell phase field was under-resolved (peak φ 0.73);
  - the late small-strain calculation failed at the native setting.
- The recent free-vertex doublet and moving-contact transport work is a plausible base, but the roadmap doesn't mention it.
- **Recommendation:** add a step 0, a solver qualification on a fixture with a known answer: a two-lens neck at a three-cell edge under a set pressure difference, refined twice. Give a cost estimate for the 64-cell run before committing to it.

### 6. Earlier results that should shape the plan are missing

- **Inflow selection** (run by another session, my audit pending): no dominance in 504 runs. This is the reason merger was tested at all.
- **Contact-opening Stokes study:** contact conductance follows the logarithmic lubrication law and rises only 20–38× as a pocket grows. This bounds the "recompute conductance as walls move" step in step 3.
- **Conductance bound:** the 0.003× primary comes from this bracket, which spans 4 × 10⁻⁵ to 3 × 10⁻². Step 3 should carry the bracket ends, not only 0.003×.
- **Stage 6:**
  - It already starts from a dividing zygote.
  - It shows one pocket from the first observation, with no coarsening.
  - Seal and commit times were identical in all 24 runs, and the run had no noise.
  - Step 4 should say how it differs from Stage 6 and what Stage 6 lacked.
- **Shape deep review:** the axis was cleavage memory, and the zero-cue tissue had a 3:1 founder bias. Step 4's draw of eligible contacts matched for area and radius is the right null. It should also stratify by founder lineage, so that cleavage memory is not read as emergence.
- **Identity strategy:** step 4's "small zero-mean fluctuations" should be the single early zygote fluctuation the project adopted, not new per-cell noise.

### 7. Success is not defined numerically

- **"One side" has no threshold.** Step 4 defines the normalised offset but sets no bar. Embryo onset offsets of 0.68–0.75 against Stage 6's 0.21–0.57 suggest a benchmark.
- **"Persistent" has no window** in hours.
- **"Enclosed 3D fluid region"** needs a minimum volume and a containment tolerance.
- **No forecasts or stop rules** for steps 3–5 beyond "proceed only if". Each step should carry pre-registered forecasts, as the recent studies do.

## Smaller points

- **Step 1 decision.** "A numerically qualified negative result favors testing drainage without fusion." Also say what a positive result licenses, so a positive is not treated as transferable before steps 2 and 3.
- **Step 3 synthetic images** at movie resolution are a good idea. Also run the same segmentation on them as on the real stacks.
- **Step 4's 0.05 axis-ratio benchmark** should cite where it came from. It carries over from an earlier plan.
- **Citations.** The roadmap cites Dumortier 2019 and Schliffka 2024 through PubMed. The merger study's size proxies are from Dumortier Fig. 1B, and the roadmap should say that this is a later-stage cross-section.

## Suggested order

0. Qualify a moving-wall solver on a two-lens three-cell-edge fixture.
1. Measure starting sizes and angles (current step 2), name the calibration and reserved embryos, and state the required resolution.
2. Run the local opening test (current step 1) on events that are robust across the measured bracket, with sourced bounds on pressure and adhesion.
3. Run the tissue test (current step 3) with the stall cap and conductance bracket as declared variables, and lens fill fraction as an outcome.
4. Run zygote emergence (current step 4), stated against Stage 6, with founder-stratified nulls and the single-fluctuation noise model.
5. Run the held-out prediction and the identity coupling (current step 5), only if a named unused embryo exists.

I did not edit the roadmap.
