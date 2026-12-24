# Review of the six-stage blastocyst test plan

Claude session, 30 November 2026, about 20:30 EST, at the user's request.

**Reviewed file:** [`docs/blastocyst_test_plan.md`](../docs/blastocyst_test_plan.md) (20:15, sha256 b2846d17…).

**Supporting checks** (all post hoc, read-only; scripts and outputs in [`archive/study-reviews/2026-11-29-latest-findings/`](../archive/study-reviews/2026-11-29-latest-findings/)):
- [`inner_outer_check.py`](../archive/study-reviews/2026-11-29-latest-findings/inner_outer_check.py) / [`.txt`](../archive/study-reviews/2026-11-29-latest-findings/inner_outer_check.txt);
- the tension-belt numbers below, recomputed from `zygote-tension-belt-v1/comparison.json` and the arm trajectories;
- the five PubMed references, checked through the NCBI E-utilities API.

## Verdict

**The direction is right.** Moving the shape objective from whole-tissue elongation to cavity formation and position fits the biology and the negative results:
- in the mouse, the first lasting geometric asymmetry is the blastocoel, not the outer envelope;
- every scalar tension and adhesion experiment in 1307 bounded tissue-level effects near 1% or below.

**The staging is sound:**
- measurement definitions come first;
- verified hydraulics on the CPU come before 3D;
- initiation is tested separately from growth;
- hydraulics alone is tested before identity coupling;
- the opening law is blind to address, chemistry and cleavage direction.

**The citations are accurate.** All five PubMed IDs resolve to the papers described: Dumortier 2019, Zenker 2018, Schliffka 2024 and Ryan 2019, with Chan 2019 cited via Nature.

**Four problems should be fixed before anything is registered:**
1. The belt result is reported as a tissue extension, but it is not one.
2. The stage 5 "withheld" target is published.
3. No stage creates trophectoderm and inner cell mass identities, yet stage 6 scores identity within the ICM.
4. In the current circuit, fates lock before any cavity could form. So stage 6's identity question is answered in advance.

## 1. The tension-belt result is misdescribed in the plan's motivation

The plan says the belt "extended the tissue by 0.187% and 0.220%". Those are the belts' total axial changes, but **every arm, including native, lengthened along the same axes**: native +0.116% and +0.115% by t = 28.5. The tissue is still relaxing from its cleavage anisotropy ([followup9](../archive/study-reviews/2026-11-29-latest-findings/followup9.md)).

**What the belt specifically did** (from `comparison.json`):

| | Belt A | Belt B |
|---|---|---|
| Excess over native / shuffled / uniform at t = 28.5 (pp) | 0.071 / 0.051 / 0.092 | 0.105 / 0.094 / 0.092 |
| Same excess at t = 27.075, the first sample | 0.072 / 0.051 / 0.091 | 0.100 / 0.094 / 0.091 |
| Excess over native at t = 28.575, first release sample | −0.00001 | 0.00006 |
| Change in RMS cell-centre spread along the axis vs native, t = 28.5 | −0.001% | +0.010% |

**This is a step response, not a deformation:**
- the full excess appears within the first 0.075 time units;
- it stays flat for 1.5 units, with no creep;
- it disappears within one sample of release;
- cell centres barely move: about 0% and about 10% of the union's excess for A and B.

Most of the measured "extension" is a fast, fully reversible change in how the diffuse cell occupancies fill the union. It is not cells moving along the axis.

The plan should say that the belt produced **no tissue-scale mechanical response on the 1.5-unit window**, beyond an instantaneous ~0.1 pp change in occupancy.

**Why this matters for the blastocyst plan:**
- The mechanics has at least two time scales:
  - a fast one, under 0.075 units: interface and occupancy re-profiling;
  - a slow one, several units: the cleavage anisotropy decays over about 10.
- A cavity that pushes cells around will act on the slow mode. Stage 3 should report both time scales and choose observation windows from them.
- The union covariance is contaminated by the fast occupancy mode. The cavity readouts (pocket volumes, dominance, offset) should come from a sharp fluid-compartment variable, not from shifts in the diffuse union.

### My belt forecasts (followup9, written before outcomes)

| # | Forecast | Observed | Held? |
|---|---|---|---|
| B1 | Each belt exceeds all three controls along its own axis at t = 28.5 | All six excesses positive | Yes |
| B2 | The full forced criterion holds on both axes | A: all under 0.1 pp. B: over native 0.105, but over shuffled 0.094 and uniform 0.092 | **No** |
| B3 | Excess over native shrinks from 28.5 to 30 | 0.071 → 0.001 and 0.105 → 0.009 | Yes |
| B4 | If B2 held, persistence would also pass, through slow relaxation | Void, because B2 failed | Void |
| B5 | No N/G label changes between arms by t = 30 | 0/64 in every arm. All cells have \|log N/G\| ≥ 5, so this is near-forced | Yes |
| B6 | Change in the whole-tissue principal ratio under 0.05 | ≤ 0.0015 | Yes |

**My B4 reasoning was wrong.** I expected the forced change to relax slowly after release. It vanished within one sample, because it was never a slow tissue deformation.

## 2. Stage 5's held-out target is already published

The preferred prediction is "the fraction of chimeric embryos whose dominant lumen lies on the experimentally altered half". The plan says the "withheld magnitude is the prediction to score". But that magnitude is published:
- the Dumortier 2019 abstract states that chimeric mutant embryos were used to "successfully manipulate the final position of the lumen";
- the embryo counts are in the paper's figures.

Every agent working here has web access. As with the reserved Kim-Yip results, a published number cannot be scored as a blind target unless exposure is controlled and recorded.

**Options:**
1. **Declare it a consistency check, not a prediction.** This is the simplest and most honest option.
2. **Quarantine it.** Record which agents have read the figure. Freeze the model, the mutant-to-parameter mapping and the prediction before anyone opens it. Treat any agent that has read it as exposed.
3. **Predict something the paper does not report.** Examples: a different chimera proportion, a dose series of a contractility or adhesion inhibitor, or a timing shift. Get the outcome from new or unreleased data.

**The mapping is the larger risk.** "Mechanically justified intervention range" maps a genetic mutant onto model tension, adhesion or leak parameters. Mutant phenotypes are not measured in those units, so the mapping is a free choice. Once the qualitative direction is known, it can be tuned toward the answer, even unintentionally. Freeze it from independent measurements, such as pressure, contact angle or cortical tension in the mutant cells, before any lumen-position outcome is computed.

## 3. Missing stage: trophectoderm and inner cell mass

In the model, every cell carries the NANOG/GATA6 circuit and resolves to N-high or G-high. That includes the outer cells. In the mouse:
- outer cells become trophectoderm through polarity and Hippo/YAP signalling at the 16–32-cell stages, and do not take part in the epiblast/primitive endoderm (EPI/PrE) decision;
- the trophectoderm is also the pumping, sealing epithelium that makes the cavity.

The plan acknowledges this in stage 4 ("neither assigns trophectoderm identity"). It defers seal emergence to "a later fresh-zygote run", but no stage contains it. Stage 6 then scores "daughter retention within the ICM" and "lumen-facing enrichment", which needs an ICM defined by fate, not only by position.

**I recommend an explicit stage between 4 and 6:** outer/inner fate from exposure and polarity. It should be checked against the known inside/outside proportions before the N/G circuit is restricted to inner cells.

**My check of the stage 4 preparation** ([`inner_outer_check.py`](../archive/study-reviews/2026-11-29-latest-findings/inner_outer_check.py), 1307 zero-cue t = 27, union threshold 0.5):
- **49 cells touch the exterior and 15 are fully inside.** A quarter of cells inside is a plausible inner cell mass fraction for this stage.
- **There is no enclosed void.** Any cavity must come from the new fluid compartment, as the plan intends.
- **The diffuse exposure proxy used for the belt does not separate inner from outer cells.**
  - Inner cells score 0.71–0.98 of the maximum exposure; outer cells score 0.78–1.00.
  - 3 of the belt's 32 "most exposed" cells are inner.
  - Stage 4's "sustained contact with the external medium" should use a sharp exterior-adjacency rule, with a threshold-sensitivity check, not that proxy.

## 4. Stage 6: in the current circuit, the identity coupling is predictable in advance

**The order of events differs between model and mouse:**
- **Model:** across our histories, N/G profiles are sustained from about t = 18, and every cell is resolved by the 64-cell endpoint, with |log N/G| ≥ 5 at t = 30 in 1307. Followups 5–8 showed what happens after that: the wide hysteresis window locks fates, and only families near the separatrix respond to perturbations, all-or-none.
- **Mouse:** Ryan et al. report that EPI/PrE segregation "directly follows lumen coalescence", and that reducing lumen expansion impairs PrE specification.

So if cavitation in the model starts at or after the 32–64-cell stages, as stage 1's staging implies, the cavity arrives after the decision. The predictable result of "hydraulics with the N/G circuit reading the changing environment" is no change in marker proportions beyond a few near-separatrix cells. That would not test whether the lumen matters. It would restate the fate locking.

**To make stage 6 informative:**
- **Align the clocks first.** Model time is uncalibrated (the plan says so). Stage 6 needs at least a common developmental clock, such as cell-cycle number, that orders cavitation, TE/ICM specification and N/G onset as in the embryo.
- **Include an arm in which the N/G decision overlaps cavity expansion.** One way is the delayed-bifurcation version suggested in [followup5](../archive/study-reviews/2026-11-29-latest-findings/followup5.md): the circuit stays monostable until a developmental timer, such as rising FGF4 production or receptor level, moves it through the fold. Without this, the result is known before running.
- **Be wary of a luminal FGF4 pool.** It will mostly matter for the few families still near the separatrix. With locked fates, any effect will be a dose effect on those few families.

## 5. Stage 2: hydraulic verification

The tests are well chosen. Four sharpenings:

**One-pocket equilibrium.** "Balanced osmotic and hydrostatic pressures" can be read as both differences being zero, which contradicts the 2γ/R Laplace jump. State the equilibrium explicitly: the pocket is hyperosmotic by exactly the Laplace pressure, Π_pocket − Π_bath = p_pocket − p_bath = 2γ/R, giving zero flux.

**Two-pocket benchmark: add the analytic growth rate, not only the direction.**
- **Setup:** two pockets of radius R joined by a channel of hydraulic conductance g (Q = g Δp), closed to the bath and cells. The channel carries solute with the water, so concentrations stay equal.
- **Result:** the volume difference grows as δ ∝ e^{λt}, with λ = gγ/(πR⁴). This follows from p = 2γ/R and dp/dV = −γ/(2πR⁴).
- **Value:** this is a stronger check than the sign of the flow. It also gives the coarsening time scale needed for the stage 3–4 observation windows.

**Osmotic exchange with cells.** When pockets also exchange water across cell membranes at fixed pocket solute, osmotic dilution resists Laplace-driven coarsening. Le Verge-Serandour and Turlier (2021, PLoS Comput Biol, PMID 34478457, "A hydro-osmotic coarsening theory of biological cavity formation") gives the regimes. It is missing from the plan and is the natural reference for stages 2–4.

**Refinement criterion.** For a winner-take-all instability, "<1% change in final volumes when the timestep is halved" is nearly automatic: final volumes are 0 and V_total. Require convergence of a time instead, such as the time for the smaller pocket to lose half its volume.

## 6. Smaller points

**Stage 1 (measurement):**
- Good: the same detector on movies and resampled model output, embryos with no cavity kept in the denominator, and a frozen calibration/evaluation split.
- Microlumens are about a micrometre across. Few public movies will have the z-sampling to count them, so pocket count may be unresolved in most embryos; dominance and offset are more robust.
- If stage 5 uses Dumortier's chimeras, keep those embryos out of the calibration set.

**Offset reference (stages 1 and 4):**
- The biological axis is lumen opposite the ICM.
- Offset from the envelope centre is generic once a single lumen grows beside any cell mass.
- Recording the lumen direction relative to the inner-cell centroid would separate "off-centre" from "positioned".

**Stage 4 controls:** add a grid shift or a reflected preparation alongside the reversed-sign perturbations and rotations. In 1307 the zero-cue founder bias may be numerical (followup9). With uniform material properties, the winning pocket's position could likewise be set by discretisation.

**Cohort (stage 6):** give the "three new independent histories" independent division-schedule seeds. 1304–1306 shared seed 1301064 with 1301–1303.

**Stage 3:** removing opened contacts from the transport graph is essential and correctly flagged; the diffuse estimator's exchange across real gaps is a known weakness. Report the unresolved-interface cases rather than thresholding them away.
