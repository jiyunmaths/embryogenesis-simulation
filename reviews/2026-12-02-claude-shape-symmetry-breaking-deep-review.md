# Deep review: results and methods for the shape symmetry-breaking objective

Claude session, 2 December 2026, about 20:00 EST, at the user's request.

**Scope.** Everything in the project that bears on geometry or shape symmetry breaking, from the first shape-persistence pilot (October) to this afternoon's e2 hydraulics studies. That is three lines of work:

- **A. Tissue-scale shape** in the 3D phase-field embryo: does chemistry, identity or polarity feed back on mechanics to create an axis?
- **B. Contact mechanics**: doublets, junctions, four-cell vertex models and curved contacts, which are the foundation any shape claim needs.
- **C. Blastocyst cavity**: an off-centre lumen as the shape asymmetry, covering the hydraulic chain, the 64-cell network, the moving lumen, Stage 5 and the mouse-movie work.

**Sources.** The project's protocols, assessments and saved outputs, plus my earlier reviews in `reviews/` (7 November to 2 December). New since my 16:50 review today, and read here for the first time:
- `blastocyst_same_pocket_hydraulics_assessment.md`;
- `blastocyst_e2_drainage_assessment.md`;
- `blastocyst_e2_final_burst_assessment.md`;
- edits to the Stage 5, clipping, expansion and test-plan documents.

**Checks run for this review** were read-only arithmetic on saved outputs. I edited no project files, launched no studies and committed nothing.

## 1. Verdict

**The project has not yet shown shape symmetry breaking that its own mechanisms generate.** It has shown, carefully and repeatedly, where shape asymmetry does *not* come from, and it has built a good measurement programme for where it might.

| Question | Status | Basis |
|---|---|---|
| Does the phase-field tissue acquire an axis? | Yes, but it is the first-cleavage axis | Every run, including feedback-off controls |
| Does chemical, identity or polarity feedback add to that axis? | No, in every test | Every registered test from October to 30 November; largest excess +0.007 against a 0.05 gate |
| Can imposed coordinated tension reshape the tissue? | Barely, and reversibly | Tension belt: +0.19–0.22% axial length, 0.05–0.09 points over controls |
| Are the contact mechanics qualified for moving, multi-cell shape change? | No | Moving-junction qualification fails; the contact angle caps near 91° before cells merge in the production law |
| Does the hydraulic model select one off-centre cavity? | Only under an assumed junction conductance about 2 × 10⁶ times the resolved one | Power network v3 against the residual-channel study |
| Does the model predict where the cavity sits or how it moves? | Not tested by the data used so far | Stage 5 windows came from September data; the inward shift is geometric |
| Do mouse movies contradict the model? | Yes, at one point | In e2 the smaller pocket overtakes; the frozen model cannot reproduce it and supplies about a quarter of the observed inflow |

The best parts of the programme are its negative results and its recent observational work. The weakest parts are the positive claims in line C, which rest on assumed parameters, forced outcomes and criteria that passed for geometric reasons.

## 2. What "shape symmetry breaking" has meant, and how it is measured

The operational definition has changed twice:

1. **October to November: tissue axis ratio.** R = √(λ_max/λ_min) of the capped union occupancy. Feedback had to add ≥ 0.05, with late-window stability and axis identifiability.
2. **30 November: abandoned for the blastocyst.** The test plan says "the primary shape measurements will be cavity dominance and position inside the embryo. A round exterior can enclose an asymmetric cavity."
3. **1–2 December: cavity eccentricity and its change.** Centroid offset over the envelope radius, onset to peak.

Each change was reasonable. But it means that the objective as first posed (does a small set of rules break shape symmetry?) was answered negatively and then replaced with a different question. The different question has so far been answered with imposed ingredients (see §5). That history belongs in the README, which still describes item 6 only in terms of the October studies and lists cavitation as "absent" (item 7).

**Measurement issues that recur across lines:**

- **The axis-ratio metric is insensitive by construction.**
  - It is a second moment of a capped union. Internal rearrangement leaves it unchanged; the tension-feedback assessment explains this well.
  - The +0.05 gate equals about 5% of the baseline anisotropy (1.07–1.09) that cleavage already supplies. The metric can only detect a mechanism that reshapes the outer envelope.
- **Eccentricity depends on a reference centre that is rarely observed.** Only 1 of 64 November bursts, 10 early September bursts and 0 of 34 Bevilacqua frames are fully imaged.
- **"Largest pocket per frame" is not a track.** All three November embryos turned out to have gaps or leader changes (§5.4).
- **Absolute size thresholds (15 pL, 2 pL) are not comparable across embryos.** Peak eccentricity is mostly a function of volume fraction.

## 3. Line A: tissue shape in the phase-field embryo

### 3.1 Results

| Study (date) | Design | Outcome on shape |
|---|---|---|
| Shape persistence (Oct) | Seed 7, grid 40³, 16 cells; matched feedback-on, feedback-off and no-polarity branches; t = 60–180 | All branches hold an axis ≥ 1.20 aligned with first cleavage. Feedback excess −0.004 to −0.013. Fails the +0.05 gate. |
| Mechanics shape screen (27 Oct) | 48 settings × 3 histories, instantaneous derivatives | Adhesion and tension change contact weighting. Polarity alone ≈ 0. Local rates only. |
| Moving mechanics (28 Oct) | 24 trajectories, 3 histories, 60 units, adhesion and polarity | Largest axis-ratio excess **+0.0071**. Moran's I stays negative. No sorting. |
| Regulatory mechanics (29–31 Oct) | Histories 1101 and 1201, N-dependent tension and adhesion through divisions | Contacts change 1–9.5%. Axis ratio changes +0.03% to +0.19%. Same fate assignments. |
| Tension feedback, 64 cells (29–30 Nov) | 9 branches, 3 histories, gain 0.25 | Cells respond in 567/567 observations: N-high rounder, G-high longer. Tissue changes ≤ **0.14%**. Rotation < 0.52°. |
| Zygote to tissue 1307 (30 Nov) | Zygote to 64 cells, feedback on or off, zero and ± cues | Endpoint excess **+0.0034 to +0.0045**. Tissue ratio 1.087–1.092. Long axis 4–5° from first cleavage. Fails. |
| Tension belt (30 Nov) | Imposed equatorial belts, +43% contrast, 1.5 units, then release | Axial length +0.187% and +0.220%. Lead over the best control 0.05 and 0.09 points (gate 0.10). Gone after release. |
| Live ablation (30 Nov) | Remove two cells in 3 histories | Recruitment in 1 of 3. The wound barely closes (≤ 2.6% in my 8th follow-up). |

### 3.2 What this establishes

- **The observed axis is cleavage memory.** In every study the long axis lies within a few degrees of the first-cleavage direction, including with feedback off.
- **Identity-dependent scalar tension produces opposite cell-level responses that cancel at tissue scale.** This is the clearest mechanistic finding in line A, and it is well explained in the assessment: a scalar tension has no common direction.
- **The tissue is mechanically stiff to everything tried.** A 43% coordinated tension contrast changed axial length by 0.2%. Ablation barely moved neighbours. On the timescales simulated, the packed 64-cell phase field behaves like a jammed solid.

### 3.3 Method critique

- **The stiffness may be numerical.**
  - At 64 cells the phase fields are under-resolved (peak φ ≈ 0.73–0.74, radius about 5.4 dx, interface 2.3 dx; my 30 November first-tests review). The power-network assessment concedes this.
  - Diffuse, overlapping fields with strong repulsion resist neighbour exchange. The negative results are therefore conditional on a regime where the mechanics may be unable to rearrange at all.
  - No study has shown that this solver *can* produce a T1 exchange, sorting or elongation under a force known to cause it in a sharp-interface model. Without that positive control, "no shape response" is ambiguous between physics and resolution.
- **Windows are short.** Tension feedback ran 7.65 units, the belt 1.5 units of forcing. Sorting and convergent extension are slow processes. The moving-mechanics study, at 60 units, is the only long one, and it used 16-cell tissues.
- **Only scalar couplings were tested.** Tension, adhesion and a polarity term enter as magnitudes. No anisotropic or planar-polarized stress, no apical constriction and no oriented division rule driven by signalling was tried. These are the known biological routes to axis formation.
- **Gain was tested at one value (0.25).** The local screen suggested larger responses at 0.9 but with volume artefacts.
- **Replication is thin where it matters.** The October pilot is one seed on a 40³ grid. Later studies have 3 histories with cues nested inside them.
- **Divisions are prescribed.** Spindles follow cell shape, but the division schedule and the 16-, 32- or 64-cell caps are imposed, so the dominant shape-generating process is not emergent.

## 4. Line B: contact mechanics

### 4.1 Results

- **Calibration.**
  - Human free/contact tension ratio α = 0.339 (95% interval 0.257–0.458; 14 embryos).
  - The symmetric doublet reproduces the 140.4° target within 1.3°.
  - Twelve planar interface energies are within 0.09%.
- **Production law ceiling.** In my 7 November checks the stable contact angle topped out near 91° before cells merged (A = 47). Compaction-like angles (about 150°) were out of reach by tuning adhesion and repulsion alone. The project moved to a three-phase prototype that reaches 158° but forces the heterotypic tension to equal the mean of the homotypic ones.
- **Moving asymmetric junction.** Individual paths 8/8, timestep pairs 2/4, stationarity **0/8**. Evolved interfaces admit energy-lowering extra-phase insertions. **Qualification fails**, and the scorecard's decision is "do not promote the revised mechanics/contact prototype into development".
- **Free four-cell vertex model.**
  - The original rim and speed failures were observable artefacts (one-triangle rim readout; `rim-force-balance-v1`).
  - The unseen preparation qualified on 15 November.
  - Line-friction increments were not converging (3.28e-5 → 3.04e-5).
- **Curved contacts and opening.**
  - Manufactured panels pass.
  - The force-driven doublet stops on a mesh-quality guard with positive contact area (0.0206).
  - The "270 threshold" for opening was viscous drag partition; static release is near F ≈ 16.
  - Later load-release runs peel without a resting state.
  - No collision or topology change was ever simulated.

### 4.2 What this establishes

Static, symmetric, two-cell contact geometry is calibrated. Nothing that moves, is asymmetric, changes topology or involves more than four cells is qualified. The vertex and surface models were never connected to the developmental simulation.

### 4.3 Method critique

- **This line was the foundation for compaction-driven shape change, and it stopped before reaching it.** The power-network model in line C replaced it with a geometric Laguerre construction that has no force balance at junctions at all.
- **Contact angle agreement is not independent validation.** The contact tension was partly inferred from geometry, as the scorecard says.
- **Human calibration, mouse target.** The tension ratio comes from human embryos that are not stage matched.
- **Many failures were numerical and predictable:** Euler energy error proportional to F²·dt, mesh-quality guards, clock rounding and a serialization bug that hit three studies. The effort-to-insight ratio here was low.
- **The opening problem (how a contact unzips under pressure) is exactly what the cavity model needs and does not have.** Line C assumes pockets exist at every contact and that channels stay open.

## 5. Line C: blastocyst cavity

### 5.1 The model chain and what each link rests on

| Link | Result | What it rests on |
|---|---|---|
| Two pockets, hydraulics (30 Nov) | Larger pocket wins; reproduces | Standard Laplace coarsening; sound |
| Residual channel (30 Nov) | Resolved slit conductance about 1.6–6.9 × 10⁻⁴ π; time to 80% about 42,000 units | Rigid-wall 3D solve; sound |
| Contact network on archived tissues | 0/7 histories have a buried contact | Phase field under-resolved; an artefact |
| Pumped shared cells | Best 67.75% in v1. Λ = 3 × 10⁴ was then added, and v2 crosses 80% | Protocol edited after v1 outcomes |
| Power network, 64 cells (1 Dec) | 6/7 histories reach one dominant cavity (98.99%) | `G_PORT = 320π`, `G_PJ = 450π`: about **2 × 10⁶ times** the resolved slit. Protocol and metrics changed across v1 → v3. |
| N/G steering | Winner moves to a G–G contact | Forced by p ∝ γ. 88 of 328 pockets tie. The winner changes with gain. |
| Moving lumen (1 Dec) | Cavity moves inward; PrE enriches on the roof with two-way wetting | Prescribed growth schedule; wetting sign built in; gate added after v1 |
| Stage 5 lock (1–2 Dec) | Chimera 0.93 "pass"; November onset and shift "pass"; dominance fails | Winner forced by p ∝ γ; chimera metric defined after unblinding; windows taken from September |

**Reading the chain as a whole.** The model produces one off-centre cavity because of four choices:
1. every contact is seeded with a pocket;
2. a highly conductive backbone connects them all;
3. pressure falls with size, so the largest initial pocket wins;
4. a single winner at a random contact is off-centre by default (median contact eccentricity 0.69).

None of the four is derived from the project's mechanics. The one that the project measured (2) came out six orders of magnitude lower.

### 5.2 Is the cavity result "symmetry breaking"?

- With uniform tension and exactly equal volumes the network stays symmetric. The break needs a seed (±1% area) or N/G tension.
- My noise check showed that the equal state is unstable: 1e-9 perturbations give different winners. That is real symmetry breaking in the dynamical sense, and the direction is set by noise or by the largest initial area. I showed it in a review check; no registered noise ensemble has run.
- The assessment's "spontaneous symmetry breaking from 0% bias" under N/G tension is the opposite: a deterministic response to a pre-existing identity pattern.
- So the model contains a genuine instability (Ostwald-type coarsening), which is textbook, and a forced steering term. Neither is a project-specific prediction yet.

### 5.3 The observational programme (1–2 December)

This is the strongest methodological work in the shape objective:
- **Protocols precede outputs** in every study I checked. Follow-ups specified after a result say so.
- **The lock before opening the November embryos was honest** (predictions 23:16:30, first download 23:17:09).
- **The audits are real:** the e4 → e5 label correction, the truncated-download repair, the clipping phantom with positive and negative controls, and the SSBD negative screen.
- **The authors acted on criticism within hours.** After this afternoon's e2 result they tracked e1 and e4, added caveats to Stage 5, the clipping and the expansion assessments, and ran the passive-network test on the e2 overtaking.

### 5.4 What the movies now say

**About cavity position:**
- **Onset is peripheral**: 0.67–0.77 in six embryos across September and November, and 0.54 in the Bevilacqua movie. This replicates across sessions and one independent lab.
- **The "inward migration" is growth against a nearly fixed outer edge.**
  - The fixed-tip benchmark beats a fixed centre in every trajectory.
  - On uninterrupted same-pocket tracks the residual is +0.012 to +0.025 radii, well inside the 0.10 margin.
- **No embryo supplies a continuous same-pocket trajectory from onset to peak.** e1 has two missed detections, e2 has a rank exchange, and e4's peak pocket descends from the smaller of two.
- **My containment bound** (1 − r/R) shows that the Stage 5 shift criterion was near-automatic for an enclosed cavity of the observed size.

**About mechanism (new this afternoon, and important):**
- **In e2 the smaller pocket overtakes the larger.** Equal-property pockets cannot do this in the model: with identical laws the ordering is preserved. I confirm the stated threshold. At the starting sizes B's tension must be below **0.718** of A's for flow to run from A to B.
- **The frozen model supplies too little water.** With baseline pumping, the combined volume is bounded at **18.26 pL** after one hour (16.42 pL on the slower clock). I reproduce both numbers from the archived pump law. The observed minimum is 25.80 pL. Net inflow in the movie is about 0.33–0.43 pL/min, roughly four times what the frozen `J_PUMP` and time map provide.
- **216 of 216 frozen-model scenarios fail** the volume trajectories. Timing alone passes only with 16× pumping in B, including with the pockets disconnected.
- **A fitted variant passes:** 25× the nominal conductance (a 147 nm slit), 5.2× pumping in B, B's tension at 0.43 of A's, and a channel that narrows as A empties. It predicted the +35 min rates and missed the +65 min ones.
- **The final-burst data weigh against the narrowing channel.** The inferred A → B transfer *rises* between the two halves at all three thresholds, and A briefly gains faster than its modelled source allows.
- **A straight line does as well as any hydraulic curve** on the 29 interior frames (joint error 1.2598 against 1.2600–1.5979).

**Implication.** In the one event where two pockets were watched competing, the outcome was decided by pocket-specific inflow and tension. Passive exchange according to initial size did not decide it. That is direct evidence against the winner-selection rule on which the power-network result (and therefore the Stage 5 cavity positions and the moving-lumen seeds) depends. It is one embryo, after a collapse, with unmeasured flows. It is still the only mechanistic test the cavity model has faced, and it failed.

### 5.5 Method critique for line C

- **Post-outcome protocol edits in three studies:** power network (v1 → v3), pumped shared cells (Λ added) and moving lumen (gate and pilot rule). Each assessment calls its protocol frozen. The Stage 5 scorer was edited after unblinding, and the lock-time copy was not kept.
- **Forced outcomes presented as findings:**
  - N/G steering;
  - the chimera "prediction" (the winner sits on a soft–soft contact in 28/28 runs for every α < 1);
  - roof enrichment under a wetting law with the chosen sign;
  - the luminal "inversion" from an empty pool.
- **Missing controls:** a sign-reversed tension or wetting law; a noise ensemble; a rerun at the resolved conductance; a seed rule independent of the power-network winners.
- **No mechanics in the cavity model.**
  - The Laguerre foam has prescribed volumes and tensions but no junction force balance, no contact opening and no trophectoderm stretching.
  - The moving lumen prescribes f_cav(t).
  - The model cannot predict *when* or *how fast* a cavity grows, which is exactly what the e2 data constrain.
- **No TE/ICM emergence.** Inner cells are defined geometrically (`wall_area == 0`). Fates lock (t ≈ 13) before the cavity matters, so the cavity cannot influence identity in the current coupling.
- **The time and pressure anchors are loose.**
  - The 36-unit horizon was mapped to 4 h from September growth.
  - The model's dominance time is 1.3–1.7 h against 4.6 ± 2.7 h observed.
  - The inflow is about 4× too small on the same map. These two errors pull in opposite directions, so no single rescaling fixes both.
- **The imaging data cannot support whole-embryo claims.** Almost no cavitating frame is fully imaged, and the Bevilacqua envelope estimate swings between 224 and 618 pL.

## 6. Cross-cutting assessment

**What the project does well:**
- Registers before running, preserves failures and reports misses (the dominance miss, 0/4 coverage, 216/216).
- Separates numerical gates from scientific claims.
- Pairs conditions by checkpoint and counts histories, not runs, as the unit.
- Audits its own data provenance to a standard well above most published work.

**What undermines the shape conclusions:**
1. **Positive results arrive with imposed ingredients; negative results arrive from emergent ones.** Everything emergent (feedback on tension, adhesion, polarity) gave nothing. Everything that "worked" (the backbone, steering, wetting, the growth schedule) was put in by hand.
2. **Ungrounded parameters carry the headline.** The junction conductance, the pump rate, the time map and the wetting coefficients are not constrained by the project's own resolved calculations, and in two cases they contradict them.
3. **There is no positive control for the mechanics.** No one has shown that the phase-field solver, at the resolution used, can rearrange cells when it should.
4. **Criteria have been tuned to data already seen.** September was used both to calibrate and to set the November windows.
5. **Speed over consolidation.** About 15 blastocyst studies in three days, several superseding their own protocols. The README, current_state and results ledger have not been updated since 20–30 November and do not mention any of line C's limits.

## 7. Recommendations, in priority order

1. **Give the phase-field mechanics a positive control.** Take a small tissue (8–16 cells, well resolved, peak φ > 0.95) and impose a stress known to elongate or sort it, for example anisotropic line tension or differential adhesion at a sharp-interface-validated strength. If it does not respond, the negative results in line A are about the solver. If it does, repeat one 64-cell test at matching resolution.
2. **Rerun the 64-cell network at the resolved conductance and with a noise ensemble.** State plainly whether one cavity still forms in a biological time, and what distribution of positions it has. Without this, the cavity result is conditional on an assumption that the project itself measured to be wrong by about 10⁶.
3. **Replace "largest initial pocket wins" with a rule that the e2 data can test.** The data ask for pocket-specific inflow (pumping per area, or a local osmotic source) and possibly tension. Register, before fitting, which observable in the second embryo with co-visible pockets (e4 at 05:24) the fitted e2 parameters must predict.
4. **Add the missing mechanics to the cavity model.** At minimum: contact opening under pressure (the unfinished line B problem) and a pressure–volume law for the trophectoderm shell, so that cavity growth is an output. The September and November volume-time curves, including collapses, then become real targets.
5. **Redefine the shape observables.**
   - For tissue: add an envelope-independent measure, such as neighbour-exchange counts and cell-centre strain, next to the axis ratio.
   - For cavities: use the same-pocket residual from the fixed-tip or containment prediction, conditioned on volume fraction, and score onset position only on fully imaged frames.
6. **Test one anisotropic coupling.** Scalar tension cancels by symmetry. A polarity-oriented stress or a signalling-oriented division axis is the smallest change that could add up across cells. One registered study with a sign-reversed control would settle whether line A is closed.
7. **Consolidate the record.** Update README items 6 and 7 and the results ledger with:
   - the negative tissue-shape results;
   - the conductance caveat;
   - the forced outcomes;
   - the e2 contradiction.

   Disclose the superseded protocol versions, and archive the lock-time Stage 5 runner or state that it is lost.
8. **Hold new blastocyst modelling claims** until items 2 and 3 are done. The observational work can continue: it is producing the constraints the model needs.

## 8. One-paragraph summary for the record

Across the registered tissue studies (October to 30 November), chemistry-, identity- and polarity-dependent mechanics changed tissue shape by at most 0.7% of the axis ratio, and the axis that exists is inherited from first cleavage. That negative result is robust across histories, but it has never been checked against a positive control at adequate resolution. Contact mechanics are calibrated only for static symmetric doublets. The blastocyst cavity model yields a dominant off-centre lumen through an assumed conductance about two million times the resolved value, a size-ordered winner rule and a prescribed growth schedule, and its apparent validations were either forced by construction or guaranteed by geometry. The mouse-movie analyses are careful and have produced the first real constraint: in November e2 a smaller pocket overtook a larger one with about four times the inflow the frozen model allows. The frozen model fails that test in all 216 scenarios.
