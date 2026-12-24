# Review of the shape-objective summary

Claude session, 6 December 2026, about 12:30 EST, at the user's request. The document reviewed is `/home/sji/.gemini/antigravity/brain/180345dd-2eb8-42d2-aaf1-e5568aed221d/shape_objective_summary.md` (181 lines, "as of 6 December 2026", written by another agent). I read all of it and spot-checked about a dozen of its figures against the source assessments and my own notes. I re-ran nothing.

## Verdict

**The numbers are accurate and the overall verdict is right, but several conclusions are stated more firmly than the evidence supports.** I found no wrong number in the figures I checked.

## What it gets right

- **The headline:** no spontaneous, calibrated, converged shape symmetry breaking yet, and every run that reached 80% dominance leaned on at least one unphysical scaffold.
- **The five-track structure and the claims ledger** match the record as I know it.
- **The priority order at the end** matches the plan now being followed.

Figures checked and found correct: the v4 agreement (7.35 × 10⁻⁷) and minimum share (85.42%); the pressure-law comparison's four dry runs and 19 of 20 identity matches; the low-water ladder shares; the roof enrichment of 63.5% ± 12.1%; v\* of 0.21–0.30 units; the stall and opening pressure ranges; and the 53-of-53 reproduction gates.

## Where it overstates

1. **"Exact diagnosis" of why cavity emergence stalls.** The 14,000× osmotic mismatch is real arithmetic, but that it is what blocks nucleation and coexistence is a desk hypothesis. No run has tested it. The algebraic osmosis rule, the lens law and the stall pressure are recommendations from my [calibration-inputs note](2026-12-06-claude-calibration-inputs.md). They rest on unverified inputs: the Dumortier pressures I could not read, a contact angle from memory, generic pump capacity, and an unmeasured seed radius.
2. **"Two genuine structural results" (section 6.1).** Both came from runs using the 2 × 10⁶× inflated conductance. Sealing being necessary is close to built in: an unsealed model vents by construction. The roof enrichment of GATA6-high cells follows from the sign of a coupling that was designed in (my 1 December review).
3. **Blastocoel onset "robustly eccentric" in 6/6 embryos.** The same section notes that 0 of 4 November embryos are strictly evaluable for a whole-embryo centre without proxies. Those embryos were also unblinded, and the scorer was edited after opening. "Supported, with those caveats" is fairer.
4. **The inward shift as passive expansion** rests on one embryo (e1), with the decomposition made after seeing the data.
5. **Track 1 "cleanly negative".** Its own caveat says the 64-cell phase field was under-resolved and no positive control for neighbour exchange was run. "Negative under that model" is the supportable claim.
6. **Identity "proving" robustness.** The source is 19 of 20 runs identical, with one run differing in 2 of 64 labels. That is strong evidence, not proof, and the "100% identical" wording contradicts the 19/20.
7. **The convergence study "will determine" whether paths are chaotic.** It has one perturbation run on one history. That can indicate sensitivity; it cannot settle it.

## Errors of fact or framing

- **Next decision 2** reads as if `physical()` plus `calibrated()` deliver the physical model. `calibrated()` only changes the osmotic coefficient, and the module itself warns that this alone is not a model. Algebraic osmosis and the lens law are unwritten model changes, and neither preset has been run.
- **Next decision 1** says to retain the `original["move"]` fix when porting v4's integrator. That bug belonged to the patched archive chain. The clean module has no patching, so there is nothing to retain.
- **"Roughly 50 registered studies."** Many of the shape studies are archived study reviews rather than pre-registered ones, so "registered" is too broad. I have not counted them.

## What is missing

- **The water budget.** The only passing configurations needed unlimited donor water or about ten times the embryo's own water.
- **The cavity's scale.** The envelope term caps total water near 2 pL, about 1% of embryo volume, so even the "cavities" are early-pocket sized.
- **The risk in calibration.** At physical scale each pumped pocket approaches the stall pressure regardless of size, which stabilizes many pockets. Recalibrating may make single-cavity selection harder; the summary presents it only as a fix.
- **Loose ends.** Live-implicit v2 is built, unregistered and should be retired. `matched-lip-routes` is still unreported.

## Suggested edits

- Label sections 7.1 and 9.2 as hypotheses and planned model changes, not findings.
- Move the two section 6.1 results under the conductance warning and mark them as conditional and near-forced.
- Add the unblinding and coverage caveats to the onset claim in the ledger.
- Replace "proving" and "cleanly" with the bounded statements above.
- Add the three missing items.
