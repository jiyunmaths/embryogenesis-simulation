# Formation under slow (coloured) noise: DRAFT protocol

Claude session, 26 November 2026. **Design record. Built and registered 26 November as `coloured_formation_protocol.json`; not run when registered** (where they differ, the runner and its build notes decide; build record: `coloured_formation_build_notes.md`). Version name `coloured-formation-v1`. It follows lasting-fates-v1, where slow noise at matched variance raised switching 8 to 14 times (L7). It reruns the formation map of noise-gain-settled-v1 under that noise.

## Question

Every formation result so far used white noise: that both groups form from noise alone, and that gain share S depends on CV·√Omega. Real expression noise is slow, because Nanog mRNA (half-life about 4.7 h) outlives the protein (about 2.1 h).

1. Does formation under slow noise at a given Omega behave like **white noise at a smaller Omega, Omega/κ**?
2. If so, what is κ?
   - **κ = 1** (the variance match) would leave the white-noise results as they stand.
   - **κ = 3.25** (the low-frequency match from the calibration) would make every earlier Omega read about three times too weak.
   - **Linear filtering** predicts something in between, and it differs by kinetics (below).
3. Is there **one** effective Omega per kinetics, or does each readout need its own?

The answer decides whether the white-noise map and the Omega calibration window can be carried over to slow noise, or whether later noise studies need coloured noise built in.

## What was worked out before this draft

Script and output: `archive/study-launches/2026-11-26-coloured-formation/design/start_spectrum.{py,json}`. These are deterministic, with no noise and no outcomes.

**Which part of the noise a cell responds to.** The coloured input is an OU process with correlation time τc = 2.248 units, scaled by c = √((1+τc)/(2τc)). For a linear mode that decays at rate λ, or grows at rate μ (use λ = μ), the ratio of coloured to white variance is

  κ_lin(λ) = (1+τc)/(1+λτc).

This is 1 at λ = 1 (where the variance was matched) and 3.25 as λ → 0. I derived it by hand, and the build should check it with a test.

**The slowest one-cell mode at each kinetics' homogeneous state:**

| Kinetics | Start state | Slowest mode | κ_lin |
|---|---|---:|---:|
| none (published) | stable; this is the start state | decays at 0.089 (about 11 units) | **2.70** |
| Kin2 x0.5 | unstable coexpressing point; the start drifts toward it | grows at 0.480 | **1.56** |
| vsn1 x2 | weakly unstable | grows at 0.049 | **2.92** |

So linear filtering predicts that slow noise acts about 2.7 to 2.9 times stronger in published and vsn1 x2 kinetics, but only about 1.6 times stronger in Kin2 x0.5. There, a fast instability amplifies the noise before its slow part matters.

Formation in the published kinetics is an escape from a stable state, which is nonlinear. κ_lin is the weak-noise guess along the slow direction, not a derivation.

**Already-known white results** (noise-gain-settled-v1, both parts; used here only for sensitivity):
- **S at CV 0.10** rises with Omega over 25 → 100 → 400:
  - none: 0.39–0.41 → 0.68–0.69 → 0.82–0.85
  - vsn1 x2: 0.28–0.34 → 0.52 → 0.68–0.73
  - Kin2 x0.5: 0.30–0.32 → 0.31–0.46 → 0.57–0.68, flat and unreplicated between 25 and 100
  - A κ of about 3 is about 1.7 doublings of Omega, so S moves by about 0.15–0.25 for none and vsn1 x2. Seed-to-seed scatter is 0.04 to 0.06.
  - Kin2 x0.5 may not resolve κ at all.
- **Published kinetics at CV 0 form both groups** in 100%, 40–50% and 0% of histories at Omega 25, 100 and 400. That is the steepest readout.
- From lasting-fates-v1 (switching, not formation): at Omega 25, coloured noise raised r 13.6, 8.4 and 14.1 times. Against the white Omega ladder, that is roughly κ ≈ 1.7 (none) to about 5 (Kin2 x0.5) for *switching*.

**No noisy pilot was run.** Build feasibility will report gate values only, on seed 20261216.

## Design

- **Circuit and integrator:** noise-gain-settled-v1's, unchanged:
  - 16-cell shared pool, published start state, kinetics switch at t = 0;
  - paired steps 0.00125 and 0.0025;
  - noise on for t = 0–60, then off, with the tail to t = 600;
  - noise stream [seed, 7, history, cell];
  - 6 gain vectors × 8 replicates = 48 histories;
  - rest and continuation checks at t = 600.
- **White arms** use `noise_gain_map.integrate` as it is.
- **Coloured arms** feed xi = c·√dt·η through the unchanged `Batch.step`, as in lasting-fates-v1:
  - η is an OU process with τc = 2.248, started from its own stream [seed, 9, …];
  - the coarse level uses the mean of two fine η values;
  - η is dropped at t = 60.
- **Kinetics:** none, Kin2 x0.5, vsn1 x2.
- **Gain CV:** 0 (noise only) and 0.10 (the most sensitive S range in the white map).
- **Omega, white:** 12.5, 25, 50, 100, 200, 400. A ladder of doublings, to interpolate on.
- **Omega, coloured:** 25, 50, 100, 200, 400.
- **τc arm:** none, CV 0.10, coloured Omega 200, at τc = 1.0 and 5.0 (c recomputed for each). κ_lin there is 1.84 and 4.15, against 2.70 at τc = 2.248.
- **Batches:** 36 white + 30 coloured + 2 τc = 68.
- **Seed:** 20261217 (unused). Feasibility seed: 20261216.

## Quantities (fine level, end classes at t = 600)

- **S:** gain share, the two-way ICC of N and G indicators over cells × replicates, pooled over vectors (as in noise-gain-map).
- **both:** the share of histories with at least two N and two G cells.
- **n:** the N share.
- **κ̂ for a readout y at a coloured point (kinetics, Omega_c):**
  - Find the white Omega_w with y_W(Omega_w) = y_C(Omega_c) by linear interpolation in log Omega between adjacent ladder points. Then κ̂ = Omega_c/Omega_w.
  - κ̂ is **undefined** if y_W is not monotone on the ladder for that kinetics, or has fewer than two distinct values. *(Changed at build: ties are allowed, because 'both' is 1 at both Omega 12.5 and 25 in the white map, which a strict rule would make undefined.)*
  - κ̂ is **censored** if y_C lies outside the white range, or equals an extreme the ladder holds at more than one point (a plateau). It is then reported as a bound and counts as undefined for items.
  - If y_C equals a value held at an interior tie, the lowest Omega_w is used.
- **κ̂_S for a kinetics:** the geometric mean of κ̂ from S at CV 0.10 over coloured Omega 100, 200 and 400. It needs at least 2 defined values.
- **κ̂_both:** the same, from *both* at CV 0, for published kinetics only, over coloured Omega 100, 200 and 400. It needs at least 1 defined value.

## Items (fresh seed)

| Item | Rule | Forecast |
|---|---|---:|
| F1 | S_C < S_W at the same Omega (CV 0.10) at Omega 100, 200 and 400, in ≥ 2 of 3 kinetics | 0.80 |
| F2 | κ̂_S in [1.5, 8] in ≥ 2 of 3 kinetics | 0.70 |
| F3 | κ̂_S within a factor 1.5 of κ_lin (2.70, 1.56, 2.92) in ≥ 2 of 3 kinetics | 0.45 |
| F4 | κ̂_S(Kin2 x0.5) < κ̂_S of both other kinetics (undefined fails) | 0.35 |
| F5 | none, CV 0: both_C at Omega 100 ≥ 0.75 | 0.70 |
| F6 | none, CV 0: both_C at Omega 400 ≥ 0.25 | 0.50 |
| F7 | none: κ̂_both and κ̂_S within a factor 2 of each other | 0.55 |
| F8 | coloured, CV 0.10, Omega 25 and 50: both ≥ 0.75 in all three kinetics | 0.75 |
| F9 | coloured, CV 0.10: S rises strictly with Omega over 25–400 in all three kinetics | 0.50 |
| F10 | τc arm: κ̂ rises strictly with τc (1.0 < 2.248 < 5.0) | 0.55 |
| Checks | every check passes | 0.80 |

F4 and F10 are the sharpest tests of linear filtering. F1, F2, F5 and F6 test direction only.

## Fixed readings

- **F1 and F2 hold:** slow noise forms fates as if noise were stronger. The white-noise Omega axis then understates noise for formation. The calibration window (Omega about 18–86) would read as white Omega about 18/κ̂ to 86/κ̂.
- **F1 or F2 fails:** variance is what matters for formation. The white-noise results stand at their Omega, even though switching (lasting-fates L7) does not follow this rule.
- **F3 holds, with F4 or F10:** linear filtering along the slowest mode predicts the effective Omega. Later studies can convert white results with κ_lin instead of simulating coloured noise.
- **F3 holds without F4 or F10:** the level agrees but the mechanism is not confirmed. Report it as agreement in level only.
- **F3 fails while F2 holds:** slow noise matters, but not as linear filtering predicts (nonlinear escape). Later noise studies need coloured noise built in.
- **F7 fails:** no single effective Omega describes formation in published kinetics. A white-noise result cannot be converted by one factor.
- **F5 and F6:** whether noise alone forms both groups in published kinetics over a wider range of Omega than white noise showed.
- **F8:** whether formation stays robust inside the calibrated range under slow noise. A failure would most likely be Kin2 x0.5 cells staying coexpressing.
- **F9:** whether the gain–noise structure of the white map carries over.

**Reported only:**
- every κ̂ with its bracket, including undefined and censored values;
- κ̂ from N share;
- T90;
- the coexpressing share at t = 600;
- fine against coarse;
- S_C against S_W at matched CV·√(Omega/κ_lin), as a collapse plot;
- the white arm against noise-gain-settled-v1 B at Omega 25, 100 and 400 (seed difference only).

## Checks

- **Inherited from noise-gain-settled-v1, same limits:**
  - start residual 1e-10; budget 1e-10;
  - projection rate 0.005;
  - fine/coarse class fraction 0.03 and mean level 0.03;
  - rest rate 1e-6 and rest eigenvalue −0.001 at t = 600;
  - classes at t = 600 equal classes at t = 3000 (BDF continuation);
  - the references.
- **Projection-hit fraction: the inherited 0.05, on white batches only.** Coloured batches report it.
  - Reason for white only: slow noise holds an off-state level against zero, so the clip count measures persistence, not error (lasting-fates-v1: 0.227 with noise always on).
  - *(Changed at build: the draft proposed 0.10. Over the 60-unit window, feasibility on the pilot seed gave at most 0.0088 for white batches, Omega 12.5 included, and 0.036 for coloured, so the inherited limit is kept.)* Hit fraction and projection rate are put on the 300-unit basis, as in noise-gain-settled-v1.
- **η:** mean square within 0.02 of 1; autocorrelation at the lag nearest τc within 0.02 of its exact value. Both are pooled over histories, cells and variables, every 8th fine step, separately for each τc. *(Changed at build: over the 60-unit window alone, the sampling error at τc = 5 is about 0.012, too close to 0.02. The gate instead runs the same η streams alone for 600 units. A second gate requires each coloured batch's η statistics over its window to equal the standalone run's first 60 units exactly, which ties the gated stream to the one the batches used.)*
- **Replay:** one noise-gain-settled-v1 Part B batch, (none, 100, 0.10), seed 20261210, histories 0, 9 and 47, reproduces that study's saved classes and levels bitwise to t = 600.
- **Completeness:** 68 batches, 48 histories, both levels, no failed job.
- **Seed:** none of seed 20261217's trajectories exists at registration.

## Open choices (defaults in bold; all defaults taken at registration)

1. **CV 0.10 for S.** The calibration puts CV at 0.15–0.30, but S saturates there in the white map (0.66–0.92 at CV 0.20), which blunts κ̂. 0.10 is the most sensitive range. CV·√Omega carries the result to other CVs if F9 holds.
2. **Include white Omega 12.5.** Without it, κ̂ at coloured Omega 25 and 50 is censored for any κ > 2. With it, the Langevin approximation is stretched at low states (disclosed).
3. **Include the τc arm (2 batches).** It is the only test of the τc dependence that linear filtering predicts.
4. **Noise window of 60 units, as in noise-gain-map,** so the white arms compare directly with earlier results. Coloured noise has the same total duration, but its last correlated stretch is cut at t = 60.
5. **Geometric mean of κ̂ over Omega 100–400.** These points are inside the white ladder for any κ between about 1 and 8. Omega 25 and 50 are reported.

## Disclosures

- κ_lin is derived from a linearisation of each kinetics at its homogeneous state. For Kin2 x0.5 and vsn1 x2, that state is unstable, and the start moves toward it under the new kinetics.
- The forecasts use known white formation results (noise-gain-settled-v1) and lasting-fates-v1's switching ratios, both public.
- No noisy run on any seed was made for this draft.
- The coloured noise stands in for an mRNA step, matched on variance. It is not a mechanistic model.
- Not used: late Saiz data, NG-1/3 arrays, NG-6, embryo movies. Simulation only.

## Resources

CPU only, nice 19, 4 workers, one thread each, no GPU. About 68 batches at about 6 minutes each, 4 in parallel, plus BDF continuations: about 1.5 to 2 hours, from the wall times of noise-gain-settled-v1 and lasting-fates-v1. Timeout 6 h. Output `.../output/benchmarks/coloured-formation-v1`.

## Build will need

- A runner `benchmarks/stage_response/coloured_formation.py` that imports noise_gain_map, noise_gain_settled and lasting_fates unchanged, adds a noise window to the coloured integrate, and adds a τc parameter.
- Tests:
  - white path bitwise to noise_gain_map;
  - κ_lin against simulated linear modes at λ = 0.089, 0.5 and 1;
  - the κ̂ interpolation, including its censored and undefined cases;
  - η statistics for each τc;
  - replay detection.
- An independent scorer written before results, then mutation testing.
- Feasibility on seed 20261216, gate values only.

## Stop

One run. No change to seed, ladder, items or limits after any outcome.
