# Review of the updates of 3–4 December

Claude session, 4 December 2026, about 11:15 EST, at the user's request ("review the updates I made in the last two days").

## Scope

I reviewed every shape-objective study whose assessment appeared after my [3 December morning review](2026-12-03-claude-updates-review.md), plus the revised roadmap. I read each assessment and checked file times; I re-ran nothing. Covered separately and not repeated here:

- the inflow-selection run ([audit](2026-12-03-claude-inflow-selection-audit.md));
- the pocket-merger study ([review](2026-12-04-claude-pocket-merger-review.md));
- the first roadmap ([review](2026-12-03-claude-shape-roadmap-review.md)).

**Not reviewed:** `2026-12-04-matched-lip-routes`. Its jobs were still running at 10:51 and it has no assessment yet. The test plan edit (`docs/blastocyst_test_plan.md`, 20:30 3 Dec) and the lab notebook edits were not audited line by line; I read the notebook entries for these studies.

| Line | Studies |
|---|---|
| e2/e4 two-pocket hydraulics | e2 junction pair, e2 pressure and supply, junction transfer to e4 |
| Tissue | tissue-shape transfer |
| Local junction mechanics | shape readiness, mobile rim, pressure wall, local contact, swept neck, conservative slit, axial slit, wall traction, transverse lip |

## Verdict

**The reporting is honest throughout.**

- Failures are kept and stated in the headline: the mobile-rim breach, the failed 7.5 s dry-patch forecast, the e4 timing miss, and the e2 out-of-window refill.
- Diagnostics added after a result are labelled as such.
- No assessment claims more than its numbers.

**Two problems matter more than any single study.**

1. **The local-mechanics chain has drifted into regimes with no physical meaning.**
   - Six of the nine local-mechanics studies (local contact through transverse lip) follow the closure of, or refine the flow and wall forces in, a synthetic slit whose last opening is 0.0001 µm (0.1 nm) high and carries 10⁻¹² µm³/s under 1 Pa.
   - That gap is smaller than a water molecule and 200 times below the 20 nm spacing between apposed membranes.
   - That flow is about 12 orders of magnitude below the water movements the project is trying to explain.
   - No amount of refinement makes continuum Stokes flow meaningful there. The chain needs a physical closure cutoff, and with one it would already have its answer.
2. **The pressure scale used for opening is far below the only measured blastocoel pressure, and nobody has reconciled the two.**
   - The e2 junction models drive A at 50 Pa.
   - Junction peeling occurs above 18 Pa.
   - The local fixture uses a 24 Pa load against 6 Pa of adhesion.
   - The e2 pressure-supply study itself quotes Chan et al.'s probe readings of 1.03 and 1.98 kPa.

**The revised roadmap took up most of my earlier points:**

- the starting-geometry measurement now comes first;
- the 13× pump is stated;
- the calibration embryos are named, and it records that there is no unused evaluation embryo;
- each step needs a forecast and a stop rule.

It did not take up the merger study's single-sphere group pressure, the stall cap as a declared variable, or the percolation framing.

## 1. e2/e4 two-pocket hydraulics

**e2 junction pair.**
- None of the 13 fixed settings reproduced the e2 event. The setting that matched both rates was fitted inside the same window (B's supply set from the pair gain, B's stiffness from A's loss), so that agreement is calibration.
- Out of window it fails in direction: it refills A at +0.132 pL/min against a measured loss of 0.108.
- The assessment says this plainly, and also notes that a straight line from the pre-event rates lands in the same crossover bracket. That makes the crossover bracket nearly uninformative about mechanism.

**e2 pressure and supply.**
- No combination of donor pressure and supply reproduced both later rates. Holding A at 50 Pa drains it, until B's pressure passes 50 Pa and flow reverses near +46 min.
- The higher supply uses the outcome as an input; this is disclosed.
- The new public-evidence section is useful. It reads Chan et al.'s two probe traces (medians 1.03 and 1.98 kPa, later stages) and records that the e2 tracks give no pressure or tracer.
  - **But it does not draw the consequence.** If the pocket pressures are in the kPa range, a 50 Pa drive and an 18 Pa peel threshold describe a different regime.
  - **Suggestion:** state a pressure bracket once, project-wide (my conductance bound used 10–1,000 Pa), and run the junction models across it, or say why e2 pockets should sit 20–40× below a mid-blastocyst cavity.

**Junction transfer to e4.**
- The frozen e2 junction put the crossover at minute 4.23, but A still led at 4.5 and 5.
- On the early paired observations, no change beats the junction by a factor of 4 (0.076 against 0.317 pL/min). On late B, continuing the early rate wins (0.039 against 0.195).
- This repeats my 3 Dec finding that no change beats the hydraulic forecast in e4. Two forecasts from the same e2 calibration have now lost to trivial baselines in the only transfer embryo. The e2 calibration should not be carried forward as a source law, and the tissue study correctly did not.
- **Provenance.** The forecast file (18:25:58) precedes staging of the new stacks (`stage_e4.py` 18:28) and scoring (18:29). However, `receipt.json` holds only a hash, with no external timestamp, so the order rests on file times.
- **The Dumortier screen** found no pocket under the registered rule in 52 stacks across 25 hours. As the assessment says, that limits the rule, not the biology. A rule that finds nothing in a 25-hour movie spanning cavitation is not usable for selecting events and should be revised before the roadmap's step 1 relies on it.

## 2. Tissue-shape transfer

This study is sound and appropriately modest.

- **No dominant cavity** in seven histories at four movie-range conductances. Water rises 3.6–13×.
- **The unit-conductance reference** reproduces the archived winners in 7/7 histories with only 1.3–1.4× water, so inflation and selection separate both ways.
- **Native NANOG-dependent tension** changes the leading contact in 7/7 histories and moves the water centroid by 0.05–0.14 radii. That is consistent with my 2 Dec finding that marker-dependent steering is forced by the sign of the coupling.
- **Early exterior shape change** is 10–25 times below the 0.05 benchmark.
- **No primary late native run qualified.**
- **One limitation:** one shuffle per history gives no null distribution. The native-versus-shuffle comparison is anecdotal, and the assessment says so.

## 3. Local junction mechanics

### What the chain established

- **Imaging (shape readiness).** The September stacks cannot measure starting pocket size. Only 413 of 864 known-lens insertions were recovered within tolerance, and the detector called a pocket at 50% of blank sites.
  - This is the most consequential result of the two days for the shape objective. Together with the merger finding, it means the starting size that decides connectivity cannot be measured from the available stacks.
  - The 50% blank rate deserves more weight than it gets: the method cannot reliably tell an empty site from a small pocket.
- **Supported neck.** It reproduces analytic open and closed flows, signed transfer and zero-flow controls to fractions of a percent. This qualifies the fixture's numerics.
- **Mobile rim.** It fails without support: the rim crosses the exterior and the donor goes negative. An elastic outer tissue keeps the seal through loading without a hard stop (pressure wall).
  - This is a sensible finding, but the seal depends on an exterior stiffness and chamber stiffness with no embryo values.
- **Locally conservative flow solver.** The interior-section error fell from 683% to 0.0008%. This is a real numerical gain worth keeping.

### Where the chain has gone wrong

**1. The quantity being refined is unphysical.**

| Study | Quantity being refined | Value |
|---|---|---|
| Swept neck | Last end gap at 16 s | 0.00011 µm |
| Conservative slit | End area at ×9 refinement | 1.5 × 10⁻⁷ µm² |
| Conservative slit | Flow at ×9 refinement | 1.8 × 10⁻¹⁵ µm³/s |
| Axial slit, wall traction, transverse lip | Flow and wall forces on the frozen slit | about 10⁻¹² µm³/s, forces of 100–180 aN |

- **Continuum hydrodynamics and a no-slip wall stop meaning below about 1 nm.** Apposed membranes sit 20–100 nm apart, held by glycocalyx and adhesion molecules.
- **On any physical criterion the slit closed during unloading,** probably within a second of the load being removed. The 1 Pa probe conductance fell below 0.1% of its starting value by 7.8–7.9 s on every mesh (local contact).
- **The assessments keep saying closure "requires a stated wetting or closure law".** That is correct, and it is the missing step. Setting a cutoff (for example, a gap under 10 nm counts as closed) would end this line of refinement at once.
- **The chain instead added three studies (axial slit, wall traction, transverse lip) on the frozen 16 s slit.** Their outcome cannot change any biological conclusion.

**2. The force "pass" in transverse lip is sequence-specific.**
- All 4 outer-edge patches pass the two-change rule, at about 181 and −169 aN.
- The wall-traction sequence, on the same physical patches, converged by the same rule to about 141 and −128 aN. That is 28–32% lower.
- Two refinement families settling on different values at a re-entrant edge is the signature of a stress singularity, not convergence. The force on a patch touching that edge depends on how the mesh approaches the edge.
- The assessment mentions the cross-mesh difference but places it "outside the present two-change rule". The notebook entry does likewise.
- **I would not call these forces qualified.** They should not drive a moving wall unless the edge is regularised (a rounded corner of stated radius) or the force is defined away from it.

**3. The flow "pass" in axial slit is weak.**
- The successive changes are +8.4%, +5.1%, +4.0%, +2.6%, then +4.9% on the broader mesh. They are not shrinking geometrically, and the flow has risen 27% from level 0.
- A consecutive-5% rule on a sequence that is still climbing does not bound the error. The assessment says this ("an operational mesh test").
- A Richardson estimate would be more informative. For this slit it hardly matters, given point 1.

**4. The fixture is fully prescribed.**
- The load is 24 Pa with an asymmetric profile and 6 Pa of adhesion.
- The chamber stiffness, exterior stiffness, drag, and the synthetic-second clock have no embryo values.
- The opening and reclosing times are therefore properties of these inputs.
- The 24 Pa load against kPa-scale measured pressures (section 1) means opening is close to forced at any realistic pressure. What the fixture can contribute is the open-phase conductance and the containment behaviour, and those have already been measured.

**5. The studies spawn their own successors.**
- Every assessment ends with a finer next test, and each was registered and run within about 20–60 minutes, overnight.
- The roadmap asks for a stop rule per step. This chain has none, and has produced nine studies without moving to the roadmap's step 2 event.
- **Suggestion:** freeze the local-mechanics conclusions now (opening conductance, containment needs exterior support, closure below a stated cutoff), and register the stop rule before any further refinement.

### Smaller process notes

- **Local contact.** The 7.6 s comparison was registered after the 7.5 s classification changed with the clock. That is a moved observation time; it is disclosed.
- **Mobile rim and pressure wall.** The rigid-stop diagnostic and the direct 3D comparison were registered after earlier failures. Both are labelled. The elastic-exterior arm was part of a factorial design, not a rescue.
- **Pressure wall.** Two Numba typing errors were fixed before the axial panel started. The fixes are disclosed and the source copies archived.
- **Resource use.** The axial-slit and wall-traction runs used up to 29 GiB of temporary disk on data4 and 5–7 GiB of resident memory. They ran at default priority (niceness 0 in the process list at 10:51), alongside other sessions.

## 4. Revised roadmap (09:38 4 Dec)

**Taken up:**
- step order (geometry first);
- the 13× pump stated;
- calibration embryos named (200907_e4, 200909_e1–e3) and the November movies marked as examined;
- no unused evaluation embryo exists;
- the size and angle bracket carried forward, with event identity checked across it;
- a forecast, tolerances and a stop rule required per step.

**Still missing:**
- **Group pressure.** The merger study's group pressure (single sphere at total volume) as a declared variable. This, not size alone, carries a connected group past 80%.
- **Water limit.** The 16-fold stall cap as a declared variable.
- **Closure cutoff.** A physical closure cutoff for the local mechanics.
- **Pressure range.** The kPa-versus-tens-of-Pa pressure question.
- **Observation rule.** A replacement for the observation rule that found nothing in 52 Dumortier stacks.

## Suggested next steps, in order

1. **Close the local-mechanics line** with a stated closure cutoff, and record what it established: open conductance, containment needs an elastic exterior, and closure on unloading.
2. **Set a project-wide pressure bracket** that includes the kPa probe values, and rerun the e2 junction model across it (cheap, existing code).
3. **Replace the observation rule** used for the Dumortier screen, or bound its sensitivity with injected lenses as in shape readiness, before any event selection.
4. **For any future tissue-scale merger run,** declare the group-pressure law and the stall cap, and gate containment before scoring.
