# Review of the resource-depletion cavity tests

Claude session, 4 December 2026, about 18:45 EST, at the user's request ("review the last tests which assume nutrient and oxygen depletion in the inner cells could lead to the emergence of cavity").

## Scope

Four studies, each registered and assessed within two to six minutes between 17:59 and 18:18 EST today:

| Study | Registered (UTC) | Assessment (EST) | Question |
|---|---|---|---|
| `2026-12-04-cavity-resource-delivery` | 22:59:34 | 18:01 | Does the visible e1 cavity raise oxygen and glucose in nearby tissue? |
| `2026-12-04-precavity-resource-location` | 23:03:32 | 18:05 | Did the pre-cavity depletion field mark where the cavity appeared? |
| `2026-12-04-cavity-matched-demand` | 23:08:47 | 18:11 | Does the benefit survive with total uptake held fixed? |
| `2026-12-04-depletion-triggered-cavitation` | 23:16:04 | 18:18 | Can depletion open a contact that then inflates? |

I read all four protocols and assessments and the pilot's parameter block, and I computed the pilot's local concentrations by hand. I re-ran nothing and opened no images. One literature search is cited at the end.

## Verdict

The studies are correctly executed and honestly framed. Each says it is a conditional, uncalibrated model on one exposed embryo or a synthetic sphere. The next embryo stays unopened.

But **taken together they argue against the depletion hypothesis more than the assessments say, and the one positive result is built in.**

1. **The site test is decisive, and negative.**
   - Passive depletion is deepest at the centre: 0.03 embryo radii from the centre at 2.5 h in e1. The cavity appeared at 0.77 radii.
   - A diffusion–uptake field predicts a central cavity. The blastocoel is eccentric.
   - The study's radial band (0.65–0.85 R) removes this most discriminating fact from the scored test.
2. **Inside the band, "depletion adds nothing to depth" is close to forced.** With uniform uptake, the steady concentration is essentially a function of depth below the surface, so a depth-matched residual has little left to find.
3. **The cavitation pilot does not show inner-cell depletion causing opening.**
   - At full supply, the contact's oxygen and glucose stay above the thresholds chosen for it.
   - Opening happens only when the external supply is ramped down at t = 2–3. The trigger is imposed bath deprivation, and its timing sets the opening time.
4. **The demand scenarios that produce meaningful depletion look larger than the embryo's measured oxygen use implies.** That is a rough estimate, below.

## 1. Delivery and matched demand (e1, hour 4)

- **The effect is tiny.**
  - Replacing tissue with the observed cavity raises near-cavity oxygen by 0.37 points of bath concentration (97.15% → 97.52%), and glucose by 0.28–0.47 points, at moderate demand.
  - With total uptake held fixed it is 0.12–0.36 points.
  - Only the strong-demand scenario passes the 1-point screen (2–3 points).
- **The result is largely tautological.** Removing consumers next to a region raises the concentration there, and most of the gain comes from that (0.346 of 0.368 points for oxygen). Faster diffusion through fluid adds 0.02 points. A poorly permeable lumen subtracts 0.07 points for glucose.
- **The matched-demand study correctly shows the far tissue loses slightly** (−0.04 to −0.06 points more than 10 µm away), and that the lower tail of glucose can fall.
- **These studies concern what an existing cavity does, not how one emerges.** At most they supply a benefit that could, in principle, stabilise a cavity once formed, and the benefit is under half a percent.

## 2. Pre-cavity location (e1, 1.5–2.5 h)

- **Raw result.** The future cavity sector was the most depleted of 256 sectors except one, and also among the deepest (2/256).
- **Depth-matched result.** 245 of 256 sectors were more depleted than expected. Nothing passed in 66 sensitivity comparisons. The assessment's reading, that depletion "largely rediscovered the geometry", is right.
- **Why the depth match is nearly forced.**
  - For steady diffusion with uniform first-order uptake in a convex body, concentration depends mostly on distance to the boundary.
  - Differences at equal depth arise only from curvature and shape. The 2 µm depth bins absorb almost all of the signal.
  - The protocol's pass rule demanded a non-depth signal that this model mostly cannot generate. A planted angular deficit was recovered in synthetic data, but that deficit was put into the uptake, not produced by geometry.
  - **The finding is real but predetermined:** passive depletion is depth.
- **Depth itself may not be independent of the cavity.**
  - The future cavity sector being "deep" at 2.5 h means the envelope stands farther out there.
  - Sub-resolution fluid accumulating at that site from about 2 h would push the envelope outward and create exactly that depth.
  - The protocol notes that cavity-negative frames do not exclude sub-resolution pockets. The raw match could therefore be the cavity's own early swelling, not a cause.
- **The most informative number is not scored.**
  - The global concentration minimum sits near the centre (0.03 R), while the cavity appears at 0.77 R.
  - Under the depletion hypothesis the first lumen should open where cells are most deprived, which is the core. The observed eccentric site contradicts that.
  - Restricting candidate sectors to 0.65–0.85 R hides this. I would report it as the primary negative.

## 3. Depletion-triggered cavitation pilot

**The model.**
- A delayed stress variable rises with the local shortfall below a reference concentration.
- Adhesion weakens with stress until a preset prestress (0.78) exceeds it, and the contact then opens irreversibly.
- A pump fills the opened film osmotically.

**Opening is not driven by inner-cell consumption.** I computed the pilot's local concentrations at the contact radius r/R = 0.7, using its Damköhler numbers (oxygen 1.5, glucose 0.6):

| | Oxygen | Glucose |
|---|---:|---:|
| Concentration at the contact at full supply | 0.888 | 0.952 |
| Reference below which shortfall counts | 0.80 | 0.85 |
| Shortfall at full supply | 0 | 0 |

- **With unchanged bath supply, the contact is never short.** Opening needs a combined shortfall of 0.26 (stress > (1 − 0.78)/0.85).
- **The external supply must drop to 0.56 (oxygen alone), 0.57 (glucose alone) or 0.74 (both)** for this to happen. Those are the supply levels tested.
- **So the trigger is the imposed bath ramp at t = 2–3,** and opening follows at 2.8–4.0. In an embryo nothing obvious lowers the external oxygen or glucose at cavitation. The internal analogue would be rising consumption as cells divide and mitochondria activate, which the pilot does not model.
- **The supply levels sit just past the opening threshold.** The pilot computes that threshold (a `brentq` on the opening margin). The assessment says no parameter was ramped to a target outcome. But the reference concentrations (0.80, 0.85), the prestress (0.78) and the sensitivity (0.85) together decide whether any opening occurs, and they are not independent of each other or of any measurement.
- **The positive result is the assumption restated.** The adhesion-uncoupled control never opens, and the above-threshold prestress control opens at t = 0. "Resource depletion can open a contact" means "if depletion weakens adhesion past a preset load, a contact opens". The protocol says this; the assessment's headline drops the "if".
- **Severe depletion opens but never inflates** when the pump depends on resources. The mechanism therefore needs a narrow window: deprived enough to weaken adhesion, but not so deprived that pumping fails. That window should be stated as a finding.

**Site selection.**
- All contacts were placed at one radius (0.7 R), so by symmetry the depletion is the same at every site.
- Under moderate depletion all 12 opened together, and noise changed only the timing. The largest site held 8.3% of the water, or at most 33% near threshold.
- **Had contacts been placed at all radii, the central ones would open first,** since depletion is greatest there. As in section 2, the mechanism points to a central cavity.

## 4. How large is depletion in a real embryo?

A rough estimate, labelled as mine.

- **The model.** For a sphere of radius R with uniform consumption, the drop from the surface to the centre is Δc_int = Q/(8πRD_t), where Q is total uptake. The drop across the outside boundary layer is Δc_ext = Q/(4πRD_w). Their ratio is D_w/(2D_t), which is 1–1.5 for tissue diffusivity a third to a half of water's. The internal drop is therefore about the same as the drop outside.
- **The measurement.** One study using a self-referencing electrode reported that a mouse blastocyst depletes about 0.6 µM of oxygen from the surrounding medium. Bath oxygen is about 50 µM at 5% O₂ or about 200 µM in air.
- **The estimate.** That gives a central depletion of roughly 0.3–2% of bath, or kR²/D_t ≈ 0.02–0.1. This is the studies' weak scenario, not the moderate (0.3) or the pilot's oxygen value (1.5).
- **The caveat.** The electrode reading is taken some distance from the embryo and may understate the surface drop, possibly by a factor of a few. Even so, the moderate scenario is at the upper edge, and the strong one (inner tissue at 77%) looks implausible for a 32–64-cell embryo.
- **Glucose is similar or weaker,** given culture glucose of about 0.2 mM and its lower consumption relative to supply. I did not compute it.
- **The trophectoderm consumes more oxygen than the ICM,** and a 2021 study reported lower intracellular oxygen in the ICM. A real gradient exists, but measured intracellular differences are not the same as a shortfall large enough to weaken junctions.
- **Before further depletion modelling,** anchor kR²/D to a measured consumption rate per embryo (for example Houghton 2006, or nanorespirometer data) and report which scenario that selects.

## 5. Process

- **Speed.** Four studies in 19 minutes, each assessment written two to six minutes after registration. The models are simple, so this is feasible. But it leaves no time to ask whether a registered pass rule can pass at all, as in section 2.
- **Registration order.** Registration timestamps precede the assessments, and the location study froze its forecast before scoring. The cavity direction had been studied before, which is disclosed.
- **Numerics are well checked:** an exact sphere solution, budgets to about 10⁻⁸, grid refinement, two integrators. Numerics are not the weak point.
- **Lab notebook entries** match the assessments. The pilot entry correctly says no images were used and no dominance arose.

## Recommendations

1. **Report the central depletion minimum against the eccentric cavity** as the primary site result. It is the cleanest test of the hypothesis, and it fails.
2. **Anchor the demand scenarios to measured oxygen consumption,** and state which scenario is realistic. If it is the weak one, the delivery benefit is about 0.04 points and depletion-triggered opening needs an external drop the embryo doesn't experience.
3. **If the pilot continues,** replace the external supply ramp with consumption that rises with cell number or mitochondrial activation. Place contacts at all radii, and report where the first one opens.
4. **Retitle the pilot's headline** to make the assumed coupling explicit, for example "If depletion weakens adhesion, ...".
5. **Treat the delivery result as a possible stabilising benefit of a cavity once formed,** under half a percent at moderate demand. It is not evidence about emergence.

Sources: [self-referencing electrode oxygen measurements on individual embryos (Biol Reprod 2000)](https://bioone.org/journals/biology-of-reproduction/volume-62/issue-6/biolreprod62.6.1866/Oxidative-Phosphorylation-Dependent-and--Independent-Oxygen-Consumption-by-Individual/10.1095/biolreprod62.6.1866.full) · [intracellular oxygen in ICM and trophectoderm (Sci Rep 2021)](https://www.nature.com/articles/s41598-021-99512-5.pdf) · [staged oxygen consumption overview (PMC)](https://pmc.ncbi.nlm.nih.gov/articles/PMC2804819). I took the 0.6 µM figure from the search result summary and did not verify it in the paper.
