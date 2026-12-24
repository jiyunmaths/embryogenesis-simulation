# One early fluctuation, then the equations: "sperm-entry" cue in developing embryos — DRAFT protocol

26 November 2026. **Part A uses two scoring times.** The [two-time registration](entry_cue_two_anchor_registration.json) freezes the comparison before the signed-cue results are inspected. Version name `entry-cue-v1`. It follows the user's direction for the identity objective: introduce one fluctuation at the start of development (the role sperm entry plays in breaking the egg's symmetry), then let the equations decide whether cell identities emerge as the embryo develops.

## Question

When development starts from one zygote, can a **single early fluctuation** determine which cells become which identity? Or are identities set by the small asymmetries that development itself produces (unequal cell cycles, division orientation, contact geometry)?

1. **Emergence:** with only the equations after the cue, do both identity groups (N-high and G-high profiles) form by the 32-cell stage?
2. **Control of the fate map:** does the cue decide *which* cells take which identity? The lineage of the favoured first daughter should become N-rich, and flipping the cue's side should flip the map.
3. **Threshold:** how large must the cue be before it overrides the asymmetries that development generates?
4. **Composition:** does the cue change how many cells take each identity, or only which ones?

## Evidence available before Part A

- **The 3D zygote runs already exist.** Fresh regulatory histories 1201, 1202 and 1203 (N/G/FGF circuit, `docs/fresh_regulatory_development.md`):
  - each starts from one spherical zygote with uniform chemistry;
  - cells divide to the 32-cell cap by about t = 15.3;
  - both profiles form in every history (16:16, 15:17 and 16:16 at t = 24).
- **There is no chemical noise in those runs.** Partition noise is required to be zero. Symmetry breaks only through geometry: cell-cycle jitter (0.12) and division-orientation tie-breaks, drawn per lineage address. So identities there are seeded by developmental geometry, not by an initial event.
- **One earlier single-input test exists** (`fresh_regulatory_tiny_input_assessment.md`, history 1201 only). It moved a relative 1e-6 of N between the two first daughters. Continuous chemistry changed measurably, but **no cell's final profile changed**. At 1e-6, geometry dominated. Nobody has run a dose ladder, the other histories or a sign flip.
- **The replay is cheap.** In the feedback-off branch, chemistry cannot change mechanics or division timing. So the recorded GPU geometry can be replayed with new chemistry on the CPU:
  - every recorded volume and contact knot, and all 31 divisions, are reused;
  - a replay took 2–16 minutes in the tiny-input study;
  - all three histories have saved native geometry at both clocks.
- **An October fertilization-cue screen** (`outputs/fertilization-cue/`) used a *polarity* pulse before first cleavage, on the old method, with partition noise on. It was stopped by the user after 4 of 10 jobs. Its endpoint chemistry barely moved with cue strength. It is not accepted evidence; it suggests a polarity-only cue is weak while other noise is present.

## Design of Part A (CPU only)

- **Embryos:** histories 1201, 1202 and 1203, feedback-off branch, recorded native geometry at both clocks (fine 0.000234375, refined 0.0001171875), t = 0 to 24, 32-cell cap.
  - These are three independent developmental geometries. Cells, clocks and solvers are nested within them.
- **Equations:** the unchanged N/G/F regulatory circuit and its qualified moving-geometry amount equations, from the regulatory reference replay (`archive/study-reviews/2026-10-30-fresh-regulatory-reference/run.py`). They are imported, not edited.
- **The cue (the single fluctuation):**
  - At the first completed division, after the ordinary conservative birth map, move N amount ε·(A0+A1)/2 from one first daughter to the other. This uses `embryo/regulatory_impulse.redistribute_first_daughters`, unchanged.
  - **"+" side:** lineage 0 receives. **"−" side:** lineage 1 receives.
  - Nothing else is perturbed. No later noise is added. G, ligand, geometry and every later division follow the equations and the recorded geometry.
  - The cell's chemistry is well mixed, so the cue is defined by which daughter receives it, not by a point in space.
- **Dose ladder:** ε = 0, 1e-6, 1e-4, 1e-3, 1e-2, 3e-2, 0.1, 0.3, on both sides. That is 15 arms per history.
- **Runs:**
  - **Primary:** BDF at the reference tolerances (rtol 1e-12, atol 1e-14, max step 0.0046875), both clocks. 3 histories × 15 arms × 2 clocks = 90 replays.
  - **Solver check:** Radau at the same tolerances for ε = 0 and ±0.1, both clocks. That is 18 replays.
  - **Total:** 108 CPU replays, about 2 hours with 4 workers at nice 19, no GPU.

## Scoring at the last cleavage and at t = 24

The first observation is the instant **after** the 31st conservative birth map. Both newborn daughters are present and have had zero time to evolve separately. Use the event time for each history and clock. The second observation is exactly t = 24 on the same 32 terminal lineage addresses. This distinguishes specification visible during cleavage from profiles acquired during the subsequent 32-cell interval.

Match the two cue arms and the zero-cue arm by their five-bit lineage addresses. At both times report N-high, G-high and intermediate counts, the number and addresses whose classification changes on reversal, and each transition (lineage-1-receives → lineage-0-receives). Keep intermediate cells in the denominator of 32. Equal group sizes can conceal a different set of descendants. Compare both clocks cell by cell. A clock-discordant label is unresolved on that address. The three histories are the independent units.

Use one frozen observation rule at both times. With $N_{\rm ref}=\alpha/[1+(2K)^{-4}]$ and $G_*$ the uniform circuit equilibrium, N-high requires $N>0.8N_{\rm ref}$ and $G<G_*$, G-high requires $N<0.2N_{\rm ref}$ and $G>G_*$. Every other profile is intermediate. Repeat with the original strict and loose cutoffs. Report relative marker **profiles** at these two instants. Persistence through a subsequent challenge requires a separate experiment.

- **Profiles:** the existing three-threshold profile rule of the fresh regulatory studies (primary threshold for items; strict and loose reported). Each final cell is identified by its 5-generation lineage address.
- **Formed at an observation:** at least two N-high and two G-high cells in the same history and arm at that instant. E1–E8 retain their original t = 24 definitions.
- **Changed cells Δ(ε):** the number of the 32 cells whose primary profile differs from the same history's ε = 0 arm.
- **Lineage bias B(ε):** (N-high share among lineage-0 descendants) − (N-high share among lineage-1 descendants), on a scale from −1 to 1.
- **Sign effect:** B(+ε) − B(−ε). If the cue decides the map completely, this is 2. A value of zero means equal first-lineage bias across the two arms. Individual descendants may still switch.
- **Threshold ε\*:** the smallest ε on the ladder at which Δ ≥ 4 on either side.
- **N count:** N-high cells at t = 24.
- **Reported:** onset of sustained coexistence; SD(log N); homologous log-concentration differences; when each lineage first diverges.

## Items (forecasts, to be revised before registration if the user wants)

| Item | Rule | Forecast |
|---|---|---:|
| E1 | ε = 1e-6 changes no primary profile in any history (tiny-input result extended to 1202 and 1203) | 0.80 |
| E2 | Every arm forms both groups (≥ 2 N-high and ≥ 2 G-high at t = 24) | 0.85 |
| E3 | At ε = 0.1, B(+) − B(−) ≥ 1.0 in ≥ 2 of 3 histories (the cue mostly decides the fate map) | 0.50 |
| E4 | At ε = 0.1, the favoured lineage is N-rich (B(+) > 0 and B(−) < 0) in all three histories | 0.60 |
| E5 | ε\* ≥ 1e-3 in all three histories (small cues lose to developmental geometry) | 0.65 |
| E6 | Δ is non-decreasing along the ladder on both sides in ≥ 2 of 3 histories | 0.55 |
| E7 | N count stays in 13–19 for every arm up to ε = 0.01 in every history (small cues move identities, not numbers) | 0.75 |
| E8 | At ε = 0.3, N count moves by ≥ 4 from ε = 0 in ≥ 2 of 3 histories (large cues change composition) | 0.40 |
| Checks | every check passes | 0.85 |

Item outcomes count only where both clocks agree. If they disagree, the item is unresolved, not passed.

## Fixed readings

- **E3 and E4 hold:** one early fluctuation of about 10% sets the fate map. Identity is then an emergent consequence of the equations plus the initial event. This is the user's hypothesis, supported in this circuit and geometry.
- **E3 fails while E2 holds:** both marker groups form and the cue misses the specified large lineage-bias threshold. Inspect direct address switches before drawing conclusions about cue influence. Replaying identical geometry isolates the cue effect within a history. It cannot establish which geometric feature explains the remaining pattern.
- **E5:** the size of cue needed to beat geometry, as a fraction of first-daughter N.
- **E1 fails:** sensitivity to tiny inputs is broader than the single 1201 test showed.
- **E7 and E8:** whether the cue moves identities between cells, or also changes how many cells take each.
- Profiles here are chemical. "Identity" in the strong sense also needs persistence and context tests. Those follow as a separate study on whichever arms show cue control.

## Checks

- **Inputs:** native geometry, event and mechanical-event files and the reused replay code are pinned and hash-checked. The ε = 0 BDF arms must reproduce the accepted references for 1201 (and the confirmed references for 1202 and 1203) within the earlier online-reference limit (1e-3 in log).
- **Inherited from the tiny-input study:** budget 1e-8; event budget 1e-10; birth log 1e-7; event volume adjustment 1e-7; impulse exact, with N conservation error < 1e-14; positive amounts throughout.
- **Solver agreement:** BDF against Radau at ε = 0 and ±0.1, both clocks. Same primary profile for every cell, and log-concentration differences < 1e-5.
- **Clock agreement** is reported per address for all three signed-arm labels at both anchors. Evaluate E1–E8 on all cells on each clock. Clock-discordant items remain unresolved and are excluded from the Brier denominator.
- **Completeness:** 108 BDF/Radau replays, none failed. At each anchor compare BDF and Radau concentrations and all threshold labels for the zero and both 0.1 arms. Audit all 161 regular records as before.
- **Independent early readout:** a fourth-order Runge–Kutta cross-check on every native interval can evaluate the full ladder together. It uses the same piecewise-linear geometry, amount equations and birth maps. Require positive amounts and zero-cue maximum log discrepancy below 0.001 over all 161 stored observations. Label these maps preliminary until reference replay checks finish. Compare its concentrations and individual labels against the reference at both anchors.

## Design, Part B (needs GPU; a separate study, sketched here)

Part A keeps the developmental geometry, which already contains its own asymmetries. The pure form of the user's idea also removes those. New zygote runs would use:
- **no cell-cycle jitter** (synchronous cleavages);
- **deterministic division orientation:** the first cleavage plane set by the entry direction, later ties broken by a fixed rule, such as orthogonal to the mother's axis;
- **no partition noise.**

Then ε = 0 should stay uniform, apart from grid effects, which are checked by rotating the entry direction against the grid. Any identity that forms comes from the single cue alone.

This needs a new named GPU adapter (the tie-break rule) and one GPU geometry per entry direction. With feedback off, the ε ladder can again be replayed on the CPU. The standing rule for my runs is CPU only, so **Part B needs the user's permission to use the GPU**, and its cost would be measured at build.

## Open choices (defaults in bold)

1. **Circuit: the N/G regulatory circuit**, with its own identity profiles and existing replay. The generic activator–inhibitor model (histories 1101–1103) would be the alternative. Its saved geometry includes partition noise, so it is not a clean single-cue test.
2. **Cue in N only,** matching the earlier tiny-input test. A G cue or both together would double the arms.
3. **Ladder up to ε = 0.3.** Larger values approach replacing the circuit's own state.
4. **Part A first; Part B only after Part A and with GPU permission.**
5. **Feedback-off branch only.** With material feedback, chemistry changes geometry, so replay is not valid and each arm needs its own GPU run.

## Limits

- Three geometries from one circuit and parameter set. Feedback off, so identity cannot reshape the embryo in Part A.
- No growth or cavity, and the embryo stops at 32 cells.
- The cue is a chemical redistribution standing in for whatever sperm entry does. It is not a model of fertilization biology.
- In mouse, how sperm entry relates to the first cleavage and the later axes is disputed (`experimental_embryogenesis_gap_review.md`).
- Not used: late Saiz data, NG-1/3 arrays, NG-6, embryo movies.

## Stop

One run of Part A. No change to histories, ladder, items or limits after any outcome.
