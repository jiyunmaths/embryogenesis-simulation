# Review of the pocket-merger study (`blastocyst-pocket-merger-v1`)

Claude session, 4 December 2026, at the user's request. Reviewed: [the assessment](../archive/study-reviews/2026-12-03-pocket-merger/assessment.md), its protocol, code, readouts and the run archive at `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-pocket-merger-v1/`. I edited none of that session's files.

My post hoc diagnostics use only the saved trajectories and geometry; I ran no new simulation. Script: `/tmp/claude-1000/s/938244779768/scratchpad/merger_diag.py`. Output: `merger_diag.json` in the same folder. These checks were not registered.

## Verdict

**The run is numerically sound and the reported numbers are accurate.** Every figure I checked matches the readouts, the archive is intact, and all registered gates pass.

**What it reports is not quite what it shows.** The positive result has two parts, and both come from modelling choices rather than from tissue physics:

1. **Whether lenses connect** is a bond-percolation threshold. The assigned starting size, times the 16-fold water limit, decides whether the network crosses it.
2. **Whether a connected group goes on to hold 80%** depends on how a merged group's pressure is computed. The model gives it the pressure of one round pocket of the group's total volume, while its geometry stays a cluster of small separate lenses. That makes every merged group a low-pressure sink. It then keeps pumping after the others stall and drains them through its ports.

The assessment explains the outcome by "the initial physical size assigned to each simulated pocket". That covers part 1 only.

## What I verified

- **Archive and timing.**
  - All entries in `SHA256SUMS` match, and the code copied into the archive is byte-identical to the scripts in the study folder.
  - All 38 pinned input hashes still match.
  - Timeline: protocol frozen at 20:16, registration at 20:17:51 EST, cases by 20:20, assessment 20:22.
- **Gates.**
  - 56 of 56 cases pass every gate in both arms.
  - All 112 replays of the merger-disabled control reproduce the inflow-selection leader, share and water within 0.005.
- **Quoted numbers.** All of these match the readouts:
  - medians 0.35% → 18.59% (uniform) and 1.70% → 20.10% (variable);
  - 7/7 and 6/7 histories pass at 2.357 µm, with onset at 2.60–4.62 h and 2.56–5.24 h;
  - 1307 reaches 62.31%;
  - the angle series 8.15 / 20.10 / 36.33%;
  - median compartments 258 and 255;
  - starting water 3.47–3.64% of the envelope;
  - leading group at first dominance: 133–189 lobes holding 53–57% of the envelope;
  - 13–30 lobes cross the hull, holding 5.9–24.2% of the group's water.

## Process

- **No forecasts.** The protocol was frozen before outcomes, but it registered no forecasts and no outcome-to-interpretation rules. The study cannot be scored. It is a registered exploration, and the roadmap now treats it as having "identified the physical bottleneck".
- **Containment was added after the cases ran.** `containment.py` dates from 20:20. The assessment reports it as a separate, post-run diagnostic, which is correct.
- **No audit before reuse.** The roadmap built on this study about eight minutes after it finished.

## Finding 1. Connection is bond percolation, set by size and the water cap

For every shared edge in every history I computed the footprint radius at which two equal lenses first meet on that edge.

- **The thresholds are large.** Across the seven histories the median is 7.2–7.5 µm and the 5th percentile is 3.5–4.2 µm.
- **Few edges connect at the assigned sizes.**
  - At the starting radii, 0.1–0.4% of edges connect at 1.545 µm and 0.5–1.5% at 2.357 µm.
  - Total water grows to about 14.5 times its start in every arm, so footprint radii grow by about 2.44.
  - At the grown 1% size (3.77 µm), 3.4–6.5% of edges connect. At the grown 2.357 µm size (5.75 µm), 19–24% connect.
- **That gap straddles the percolation threshold.** Each pocket has about 9 edge-neighbours (1,488 edges among 335 pockets in h1301). For that, a tree-like approximation puts the bond-percolation threshold near 1/(z − 1) ≈ 0.13 of edges.
  - The 1% conversion stays below it, at about 0.4–0.6 bonds per pocket.
  - The 2.357 µm conversion ends above it, at about 1.9 bonds per pocket.
- **So the outcome flips between the two proxies because one crosses this threshold and the other doesn't.** It is a property of the assigned starting size and of the 16-fold water limit, which I set in my contact-opening study only because it was the one condition that worked.
- **The lenses don't fit their faces.**
  - At first dominance, 90–97% of the leading group's water is in lobes whose footprint extends beyond their own contact face. The readouts include this as `dominance_outside_face_water_fraction`, but the assessment doesn't report it.
  - Even in the primary 1% conversion at time zero, 18–24% of water is in lobes beyond their face, and 1.8–4.7% is in lobes crossing the outer hull.
  - A lens that reaches past its face is passing through neighbouring cells, so most of the connecting geometry is not physically possible.

## Finding 2. The merged-group pressure law creates the winner

- **The code.** `model.py` evaluates the pressure of a merged group as `pv_laws(v_group)`, the single-pocket law at the summed volume. For large volumes that pressure falls as volume^(−1/3).
- **What that does.** A group of 160 lobes gets the pressure of a single sphere 160 times larger. Its lobes keep their individual small lens geometry, for contact testing and for pumping area. Physically, connected lobes at one pressure would sit at a pressure set by their own curvature, which merging does not lower.
- **The protocol says this** ("Each component has one pressure from its total volume"). It is a registered assumption, not a bug. But the assessment never discusses its consequences.

From the saved trajectories, for h1301, uniform pump, 2.357 µm, merger on:

| Time (model units) | Leader lobes | Leader share | Leader pressure | Median pressure of others | Leader's share of all pumping | Others still pumping |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 9 | 3.4% | 0.68 | 1.48 | 3.5% | 100% |
| 10 | 31 | 12.7% | 0.27 | 0.98 | 13.2% | 100% |
| 20 | 164 | 70.9% | 0.13 | 0.98 | 95.7% | 21% |
| 36 | 170 | 86.4% | 0.12 | 0.67 | 100% | 0% |

In the merger-off control every pocket stays within 0.02 of the same pressure.

- **After the network percolates (t ≈ 10–20),** the group's low pressure does two things:
  - **Stall.** The pump stall depends on pocket pressure plus a global shell pressure, which reaches about 7.2 by t = 20. Only the low-pressure group stays below the stall pressure of 8, so it takes all remaining pumping.
  - **Drainage.** Its ports, summed over 170 lobes, touch nearly every other pocket. A pressure gap of 0.5–0.9 drains them into it.
- **Between t = 20 and t = 36 the other pockets lose 2.1 times the starting water** (4.22 → 2.13), while total water rises only 1.16 times the start. Six late-joining lobes bring in only about 0.15. So about 1.9 starting volumes move into the leader through ports.
- **h1305 is the same:** the others lose 2.15 while the total gains 1.07. Its leader is at 76.4% at t = 20 and crosses 80% only during this drain phase.
- **At t = 36 in h1301,** the leader's lobes average 6.2 times the volume of the remaining pockets. At percolation (t = 20) the ratio was 2.5.

So percolation brings the leading group to about half the pockets. The single-sphere pressure law carries it past 80%. I expect a merged-group pressure set by lobe curvature to remove most of the drainage and the stall advantage; I did not test this.

This also accounts for most of the assessment's "local coalescence was common even when dominance never occurred". At the 1% conversion, groups stay small (≤ about 30 lobes in h1304), and their pressure advantage acts on too little of the network.

## Smaller points

- **The size proxies run the wrong way for an initial footprint.** "Large" (17.46 µm²) is the 260-minute cross-section and "small" (8.40 µm²) the 320-minute one. Both are multicellular lumen sections: water already gathered from several contacts. Using them as the median footprint of all 335 contacts biases the starting size upward. The protocol concedes they are not a calibration.
- **The angle series acts only through reach.** At a fixed volume a flatter lens reaches farther, which moves the percolation crossing. It is a third route to the same threshold, not an independent mechanism.
- **The censor is far too loose.** It applies only when water fills the entire envelope. Passing runs reach 53–57% of the envelope by 2.6–5.2 h. Embryos at cavity onset hold a few percent of their volume as lumen.
- **The fixed-lobe-fraction rule after fusion** keeps each lobe a lens at its original face centre. That is what lets the group's geometry stay "many small lenses" while its pressure is "one big sphere". The two halves of the model are inconsistent.
- **Merger is irreversible and instantaneous on first touch.** A neck that cannot carry the flux the model routes through it would change Finding 2.

## What I would do with it

1. **In the roadmap and lab notebook,** describe the result as conditional percolation plus a pressure-law sink, not as a physical bottleneck identified.
2. **Before any tissue-scale rerun,** treat group pressure as a declared variable, at least two laws:
   - single sphere at total volume (as run);
   - common pressure set by the lobes' own curvature, for example the volume-weighted lobe pressure.
   Also declare the global stall cap as a variable. Register forecasts for both.
3. **Report outcomes against the grown-footprint bond fraction** relative to the percolation threshold, which predicts the pass or fail pattern across sizes and angles.
4. **Add a containment gate before scoring,** not only as a later diagnostic. Any lobe beyond its face or the hull at a scored time should count as unqualified geometry.
5. **Use step 2 of the roadmap first.** Starting footprints and depths from early stacks decide which side of the threshold the tissue starts on.

## Not checked

- I did not re-run any case or re-implement the event-located integration. I relied on the registered two-clock agreement and the audit script's independent check for missed touches.
- I did not check the digitised Dumortier areas against the figure.
- The percolation threshold is an approximation for a tree-like network. I did not compute the exact threshold on these contact graphs.
