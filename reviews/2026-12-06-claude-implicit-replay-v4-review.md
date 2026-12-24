# Review of the repaired implicit replay (v4) and the updates since 5 December evening

Claude session, 6 December 2026, about 08:55 EST, at the user's request ("review the new updates").

## Scope

**Other sessions' work since my [continuous-wetness review](2026-12-05-claude-continuous-wetness-review.md) (18:05 on 5 December).** There is one completed study, Codex's `archive/study-reviews/2026-12-05-implicit-hydraulic-replay-v4`, assessed at 20:56. Its predecessors v2 and v3 are preserved as unqualified. The lab notebook carries the matching entries.

**Not reviewed:**
- my own work from the same evening: the pressure-law comparison, the low-water refinement, the live-geometry v1 failure, v2, the calibration note and the port inventory;
- `embryo/live_cavity.py`, which is being written by the [live-model-port session](#local_21bbcab7-5d35-4eee-a1a5-b065deabeac4) and is unfinished.

I read v4's assessment, protocol, `audit.json`, `radau-audit.json`, the four run summaries and the preserved failing report. I verified the archive checksum. I re-ran nothing.

## Verdict

**The numerical qualification holds up.**
- **Agreement between clocks.** The four replays agree within the 10⁻⁶ full-state gate, with a largest owned-water or salt difference of 4 × 10⁻⁷. The cavity share differs by about 3 × 10⁻⁹ between clocks.
- **Budgets** close to about 10⁻¹⁴.
- **The independent Radau final-interval audit** reproduces the final share to 3 × 10⁻¹¹.
- **The archive checksum** verifies.
- **The repairs are principled and disclosed.** They are local Newton trial extensions, separate free-bulk and film coordinates, exact local restart endpoints, and an exact dry-bulk invariant. Each failed predecessor is kept.

**What it qualifies is narrow, and the assessment says so.**
- **One numerically resolved replay** of an inherited, isolated 2 pL compartment.
- **Recorded geometry,** so the cells don't respond to the fluid.
- **An unlimited external water supply.**
- **A pressure and osmotic scale the calibration note shows is about 14,000 times too weak on the osmotic side.**

It is a solver result, not a cavity result.

## Points to note

1. **The Radau audit was flipped from FAIL to PASS by fixing the audit, after its verdict was known.**
   - The lab notebook records both entries: "Overall registered qualification: FAIL … final-interval Radau failed", followed by PASS.
   - **The cause was benign.** The two cavity labels are identical strings, held as a tuple in memory and as a list from JSON, so the equality test failed. I confirmed the corrected audit records `raw_label_types: ['tuple', 'list']` with equal values.
   - **The handling was good.** The fix is legitimate, it is disclosed, the failing report is preserved in `report-before-label-normalization/`, and the corrected audit re-ran the Radau integration rather than re-labelling the old result.
   - **One gap.** The failing report recorded no breakdown by criterion, so the statement that only the label check failed rests on the rerun. Future audits should save every criterion even when they fail.
2. **The dry-compartment instability is partly an artefact of salt held in dry pockets.**
   - v3 found that a dry compartment seeded with 10⁻²⁸ water grows at about 47 per time unit. v4 holds exactly dry, unconnected compartments on that dry state.
   - **The likely cause is in the bookkeeping.** Under this bundle a dry pocket keeps salt. Its concentration (salt + film)/(water + film) is then large, while the wetness factor s(v) switches its membrane flux off at zero water. Any positive water turns the flux on against a large osmotic head.
   - **Repairing it numerically is right,** as v4 does. But the constitutive question underneath is real: what should a contact with salt and no water do? It needs an answer before any calibrated nucleation test. With the osmotic coefficient raised to about 0.7 MPa, a dry pocket holding salt would have an enormous head.
   - The assessment's own limit, that a physical, water-conserving nucleation law is a separate question, points the same way.
3. **The bundle's pressure physics is uncalibrated, and the numerical pass doesn't change that.**
   - It uses the 50 Pa osmotic unit, an unlimited donor, and an inherited wall and pumping-area proxy (0.027% of the cavity's footprint).
   - The cavity's water barely changes over the window; its share rises because water leaves the other compartments.
   - So the pass shows the solver can follow this state accurately. It doesn't show that a physical cavity is being maintained.
4. **Cost.** Each replay took about 43 minutes of wall time for five model time units on recorded geometry, with four running in parallel. That is the budget the live-geometry v2 and any calibrated runs will inherit.
5. **Notebook placement.** The v4 entries sit about 7,000 lines down the lab notebook, while the top entry is the continuous-wetness study. Someone reading from the top will not find v4's result.

## Bearing on the current plan

The next steps the user approved:
1. consolidate the live model (running in its own session);
2. make the developmental path converge in timestep;
3. recalibrate the pressure scale.

v4 adds two things to that plan:
- **The consolidated module should carry v4's numerical repairs as the hydraulic integrator option,** with their regression checks: the dry invariant, local trial extensions and exact endpoints. They are now the qualified way to integrate this bundle.
- **The calibration step must decide the dry-pocket-with-salt rule before raising the osmotic coefficient.** At 0.7 MPa per unit excess, any residual salt in a dry contact becomes a huge drive.
