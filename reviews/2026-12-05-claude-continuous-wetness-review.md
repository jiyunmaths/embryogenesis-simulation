# Review of the continuous hydraulic wetness study (5 December)

Claude session, 5 December 2026, about 18:05 EST, at the user's request ("review the updates first"). This follows my [morning review](2026-12-05-claude-morning-updates-review.md) and my [ripening threshold correction](2026-12-05-claude-ripening-threshold-correction.md).

## Scope

**Reviewed:** one completed study, `archive/study-reviews/2026-12-05-continuous-hydraulic-wetness` (protocol 15:33, assessment 15:50), and the matching lab notebook entry. I read the protocol, the model note, the metadata and the assessment. I re-ran nothing.

**Not reviewed:** `2026-12-05-implicit-hydraulic-replay`. Codex is still running it (processes active at 17:51), and it has only an interim note so far.

## Verdict

**The chattering fix works.** The study separates hydraulic wetness from the 0.001 reporting cutoff, and the instability I flagged this morning is gone:

- all seven hydraulic clocks reach t=48;
- changing the reporting cutoff leaves the physical outputs bit-identical;
- the observed cavity share agrees to 0.064 percentage points across the two finest clocks.

The reporting is careful:

- the stronger full-state convergence gate is reported as failed;
- both pilots are preserved;
- the coupling audit openly says the result is maintenance of an isolated compartment, not drainage into it.

**Two things matter more than the headline:**

1. **The "maintained cavity" is an isolated bag.**
   - Over t=43–48 the retained cavity gains 0.0001 pL, and films deliver about 10⁻⁶ pL to it.
   - Its pumping area is 0.027% of its own footprint.
   - Its share rises from 85% to 92% because water declines elsewhere. Neither of its two selected film links contains water.
   - The 80% gate passes because the persistent-compartment patch keeps a disconnected 2 pL pocket alive while the rest of the tissue drains. The assessment says this plainly. The pass should not be read as a cavity being maintained by physics.
2. **The pressure law was replaced, and the new one removes the term that kept small pockets stable.**
   - The new law is P = (1 + 0.22ρ) Λ v / (v + v₀)^{4/3}, with Λ = 41.6 Pa and v₀ the volume of a 5 nm layer over the contact.
   - It drops the old law's linear compliance term (1.5v) and its envelope-crowding term (30·max(Σv − 0.8, 0)).
   - The protocol calls this a constitutive replacement, which is honest. But its consequence for cavity selection isn't stated.

## The pressure-law change, worked through

The derivative of the new law is

dP/dv ∝ (v + v₀)^{−7/3} (v₀ − v/3),

so pressure peaks at **v = 3v₀** and falls for every larger volume.

**Where that peak sits.**
- For a contact area of 10–100 µm², the 5 nm layer holds 0.05–0.5 µm³.
- With 2,681 µm³ per model water unit, v₀ ≈ 2 × 10⁻⁵ to 2 × 10⁻⁴, and the peak sits at 6 × 10⁻⁵ to 6 × 10⁻⁴.
- That is below the 0.001 cutoff for a pocket to count as wet.
- These areas are my estimate; I did not read per-contact areas from the checkpoint.
- **So under the new law, every pocket that counts as wet is on the falling branch:** a larger pocket has lower pressure than a smaller one it is connected to.

**Compare the old law** (`local_pressure` in `zygote-closed-loop/run.py`), which histories 1311–1315 actually used:
- My correction note found its peak at v\* ≈ 0.26–0.30 raw units.
- ~~Every sampled pocket at t=18 and t=24 sat below that, on the stabilizing branch.~~ **Corrected (19:15):** for the old law the orientation is reversed from what I wrote: pockets *below* v\* are on the ripening-favourable branch, and pockets *above* v\* are stabilized by the linear 1.5v term. Every sampled pocket at t=18 and t=24 sat below v\*, so on the ripening-favourable side.
- So the old law's 1.5v term doesn't stop small pockets from coarsening; it stabilizes pockets once they grow past v\*. That lets two or three survivors coexist when total water is near 0.85 (N equal pockets are stable when W/N > v\*).

**Consequences:**
- **The new law removes the stabilization of large pockets by construction** (corrected wording). Under the old law, survivors that grow past v\* hold each other in place; under the new law nothing does, so connected pockets always coarsen towards one. That removal is a modelling choice, not a calibration.
- **It also drops the envelope term.** The synthetic envelope-limited study found that confinement was what restored dominance while pumps ran. That study and this law are no longer comparable.
- **Both choices are defensible.** A pure Laplace pressure with constant tension is the standard coarsening model, as in Le Verge-Serandour and Turlier. An elastic or crowding contribution from the surrounding cells is also physically expected.
- **But together they decide the outcome of any fresh zygote run.** ~~With the old law, it isn't until a pocket reaches about 0.7 pL.~~ **Corrected:** both laws favour ripening among small pockets. With the old law, coarsening stalls once the survivors pass about 0.7 pL each, which permits two or three pockets at the simulated water level. With the new law it never stalls.
- **The law was chosen to fix a numerical problem, not from evidence about lumen pressure.** The protocol's amendment history shows the common-pressure form was introduced after the split-pressure pilot exposed an inconsistency. It was not selected by the 80% outcome; the protocol says so, and I have no reason to doubt it.

## Smaller points

- **Amendments.** The protocol was amended twice before final scoring: route staging and common pressure. Both pilots are preserved and labelled. This is acceptable practice. The final law did change after the pilot ran.
- **Donor source.** The donor law changed from a binary switch to a smooth blend (E + L·E/(E + L)). The external reservoir is still unlimited.
- **Scope.** This is time refinement of one prescribed replay, starting from the coarse developmental branch's t=43 state. The refined developmental branch, which failed at 28.8%, is untouched. Geometry and the slit mesh were fixed, so nothing here addresses spatial convergence.
- **Full-state errors grow on the last halving.** Water rises from 1.4 × 10⁻⁴ to 2.2 × 10⁻⁴ and salt from 8.2 × 10⁻⁴ to 1.1 × 10⁻³. The study correctly does not call the trajectory converged. The running implicit-integrator study is the right follow-up.

## What this means for the next test

The test I proposed was to measure, from saved runs, whether the largest pocket crosses the ripening threshold and whether rearrangement creates new contacts between wet pockets. It still applies to the saved 1311–1315 trajectories, because those used the old law. Two changes:

- **State which pressure law each analysis uses.** The old law's threshold (about 0.26 raw units) is irrelevant under the new one.
- **Test the law choice itself before any fresh zygote run.** Run the same history from the zygote under both laws, with the old law's compliance and envelope terms either present or absent and nothing else changed. If one cavity forms only when they are absent, the result rests on that constitutive choice, and the choice needs an independent physical argument, for example measured lumen pressure against volume.

## Still outstanding from earlier reviews

- `matched-lip-routes` is still unreported since its run on the morning of 4 December, with its result only in `/tmp`.
- A project-wide pressure range that includes the kPa probe readings. The new law's Λ = 41.6 Pa per model unit puts the large-pocket Laplace pressures in the tens of pascals again.
