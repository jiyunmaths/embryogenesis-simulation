# Lasting fates under continuous noise: DRAFT protocol

Claude session, 25 November 2026. **Design record. Built and registered 26 November as `lasting_fates_protocol.json`; not run when registered** (where they differ, the JSON and the runner decide; build record: `lasting_fates_build_notes.md`). Version name `lasting-fates-v1`. It follows the noise calibration (`noise_strength_calibration.md`), noise-gain-settled-v1 and noisy-pulse-v1.

## Question

Every noise study so far switched the noise off before reading fates. So we don't know whether N and G cells **keep** their identity while noise continues. At calibrated noise (Omega about 18 to 86, gain spread about 0.15 to 0.30), do formed fates last across the embryo's remaining window (about a day) and far beyond, or do cells keep swapping? And does the white noise in the model understate switching compared with the slower, mRNA-driven noise of real cells?

This is about **maintenance**, not commitment. commitment-speed-v1 asked whether a cell keeps its fate when the kinetics are returned. Here the kinetics stay fixed and the noise never stops.

## What was checked before this draft (pilot seed 20261206 only)

Scripts and outputs: `archive/study-launches/2026-11-25-lasting-fates/design/`.

- **Cost** (`cost_probe.py`): about 1.5 s per noisy unit per 48 histories at both levels, so about 15 minutes per 600-unit batch.
- **Pilot** (`pilot.py`, `pilot.json`; **this measured the outcome on the pilot seed, disclosed**). Published kinetics, gain CV 0.15, 8 histories, noise on for 300 units:
  - Both groups formed by t = 9 to 14 at Omega 25, and 14 to 18 at Omega 100.
  - Between t = 150 and 300 there were 2 N↔G switches among 128 labelled cells at Omega 25 (0.010 per cell per 100 units), and none at Omega 100.
  - The label 24 h later matched in 99.9% and 100% of cases.
  - Fine and coarse end classes agreed. **This makes L1, L5 and L9 nearly predetermined.**
- **Feasibility** (`feasibility_low_omega.py`, `feasibility_hits.py`; gate values only). The registered projection-hit limit (0.05, max over histories) is the binding gate when noise stays on:

  | Kinetics, gain CV 0.30, 8 histories, 150 units | Omega 12.5 | Omega 25 |
  |---|---:|---:|
  | none | 0.042 | 0.034 |
  | Kin2 x0.5 | **0.056** | 0.047 |
  | vsn1 x2 | 0.034 | 0.025 |

  At Kin2 x0.5, Omega 25 with 48 histories, the hit fraction is 0.035 at the fine level and 0.048 at the coarse level (CV 0.30), and 0.029 and 0.040 (CV 0.15). The normalised projection rate is 2.8e-3 against its limit of 5e-3. Budget is 1e-14 or below, and fine/coarse class and level differences are 0 and 5e-4 or below.

## Design

- **Circuit and integrator:** noise-gain-map-v1's (16-cell shared pool, published start state, kinetics switch at t = 0, paired steps 0.00125 / 0.0025, noise stream [seed, 7, history, cell], gain vectors as in v1). It is imported unchanged; the new runner sets noise_units = total_units.
- **Kinetics:** none (published), Kin2 x0.5, vsn1 x2.
- **Omega:** 25, 50, 100. 400 is dropped (outside the calibration). 12.5 is dropped: it fails the hit gate at Kin2 x0.5, and the Langevin law is poor at the low states there.
- **Gain CV:** 0, 0.15, 0.30.
- **Histories:** 48 = 6 gain vectors × 8 replicates.
- **Noise on from t = 0 to 600.** Classes sampled every 0.125 units; levels every unit.
- **Coloured-noise arm** (all three kinetics, Omega 25, CV 0.15). The white increment √(dt·(p+d)/Omega)·ξ is replaced by c·√((p+d)/Omega)·η·dt. Here η is a unit-variance Ornstein–Uhlenbeck process with correlation time τc = 2.25 units (Nanog mRNA lifetime over protein lifetime, 4.72 h / 2.1 h). The factor c = √((1+τc)/(2τc)) = 0.850 matches each gene's linear-response stationary variance to the white case. At matched variance this has **3.25 times the low-frequency power**, which is the slow-match argument of the calibration. η is driven by the same normals. The coarse level uses the mean of the two fine η values, so both levels see one noise path.
- **Batches:** 27 white + 3 coloured = 30.
- **Seed:** 20261215 (unused). Replay check on seed 20261205.

## Quantities (fine level, pooled over histories and cells, window t = 200 to 600)

- **Label:** the last of N or G a cell has been in, carried through the other classes. A **switch** is a change of label.
- **r:** switches per labelled cell per 100 units in the window.
- **P24:** over sample times t in [200, 592.75], the share of labelled (cell, t) pairs whose label at t + 7.25 equals the label at t. 7.25 units = 58 samples is 24 h at the 2.3 h clock.
- **K400:** the share of cells labelled at t = 200 that have the same label at t = 600.
- **dN:** the mean over histories of |N fraction at 600 − N fraction at 200|.

## Items (fresh seed)

| Item | Rule | Forecast |
|---|---|---:|
| L1 | none, Omega 25, CV 0.15: P24 ≥ 0.99 | 0.93 |
| L2 | none, Omega 25, CV 0 (noise only): P24 ≥ 0.99 | 0.80 |
| L3 | Kin2 x0.5, Omega 25, CV 0.15: P24 ≥ 0.99 | 0.75 |
| L4 | vsn1 x2, Omega 25, CV 0.15: P24 ≥ 0.99 | 0.85 |
| L5 | none, Omega 25, CV 0.15: K400 ≥ 0.90 | 0.85 |
| L6 | CV 0.15: r at Omega 25 > r at Omega 100 in all three kinetics (a tie fails) | 0.70 |
| L7 | Coloured r ≥ 2 × white r at Omega 25, CV 0.15, in ≥ 2 of 3 kinetics (if white r is 0: ≥ 3 coloured switches) | 0.60 |
| L8 | Omega 25: r at CV 0.30 ≤ r at CV 0 in all three kinetics | 0.55 |
| L9 | none, Omega 25, CV 0.15: dN ≤ 0.05 | 0.85 |
| L10 | Every white batch: P24 ≥ 0.98 | 0.65 |
| Checks | every check passes | 0.80 |

The forecasts for L1, L5 and L9 come from the pilot. **A low Brier score is not a success here.** The informative items are L2, L3, L6, L7, L8 and L10.

## Fixed readings

- **L1 and L5 hold:** once formed, fates in the published circuit last across a day and for hundreds of units at calibrated noise. That says maintenance is not the gap. It says nothing about commitment or embryos.
- **L1 fails:** the published circuit cannot hold fates at calibrated noise. That conflicts with the lineage restriction reported for the late blastocyst (background, not re-read here), and it would make maintenance the first gap to fix.
- **L2 against L1:** whether gain spread is needed to hold fates, as well as to place them.
- **L3 or L4 differ from L1:** the kinetic route changes maintenance. Kin2 x0.5's late N→G swaps in noise-gain-map are the reason L3 is the least certain.
- **L7 holds:** white noise at matched variance understates switching. Later noise studies then need coloured noise or an mRNA step. **L7 fails:** white noise is adequate for maintenance at this Omega. That doesn't settle it for other questions.
- **L6, L8, L10** are read as stated. A point with no switches is reported with its 90% upper bound, not as zero.

**Reported only:** r with Poisson 90% intervals at every point; N→G against G→N counts; dwell times; formation times (both groups, at least two each); P24 and K400 everywhere; fine against coarse switch counts; coloured against white at all three kinetics.

## Checks

- **Inherited from noise-gain-map, same limits:** start residual 1e-10; budget 1e-10; normalised projection rate 0.005; fine/coarse class fraction 0.03 and mean level 0.03, at t = 200 and t = 600.
- **Projection-hit fraction: 0.10** (was 0.05), **on white batches only**. See open choice 2. This is a change made before registration and is disclosed. *(Changed at build: in the full-length feasibility run the coloured batch clipped on 21.6% of cell-steps, but its projection rate was 7e-4, a quarter of the white batches'. Slow noise holds an off-state level against zero for a stretch, so the clip fires on consecutive steps with tiny corrections. The count measures persistence there, not error. Coloured batches report their hit fraction and are gated by the projection rate, 0.005, like every batch.)*
- **Replay:** with seed 20261205, none, Omega 100, CV 0.10, the first 60 units reproduce noise-gain-settled-v1 Part A's saved classes and levels bitwise. The noise stream is the same; only noise_units differs after t = 60.
- **Coloured noise:** in every coloured batch, η's mean square is within 0.02 of 1 and its autocorrelation at the lag nearest τc is within 0.02 of its exact value (e^-1.0009). Both are computed over every history, cell and variable, every 8th fine step, for the whole run. *(Changed at build: the draft's "forced to white reproduces bitwise" check cannot hold, because the coloured input is c·√dt·η, not ξ. It is replaced by two tests: the white path equals noise_gain_map.integrate bitwise, and on a linear gene, white and matched coloured noise give the same stationary variance.)*
- **Completeness:** 30 batches, 48 histories each, both levels, no failed job.
- **Seed:** none of seed 20261215's trajectories exists at registration.

## Open choices (defaults in bold; all defaults taken at registration)

1. **Omega 25, 50, 100.** Adding 12.5 covers the slow-match range, but it fails the hit gate at Kin2 x0.5 and stretches the Langevin law.
2. **Hit limit 0.10, projection rate kept at 0.005.** The hit fraction counts how often a near-zero variable is clipped, and with noise always on, Kin2 x0.5 at Omega 25 reaches 0.048. The error measure is the projection rate (mass added), which stays at 56% of its limit. Keeping 0.05 risks failing the whole study on a count that doesn't measure error.
3. **Include the coloured arm.** Without it the build is smaller, but the calibration's main caveat stays untested.
4. **t = 600, window 200 to 600.** That is 300,000 labelled cell-units per batch, so about 30 events at the pilot rate.
5. **Gain CV 0, 0.15, 0.30.** That matches the calibration's range plus a noise-only reference.

## Disclosures

- The pilot measured switching and formation for published kinetics at CV 0.15 (Omega 25 and 100, 8 histories), so L1, L5 and L9 are informed by outcomes on another seed.
- The hit limit is raised from 0.05 to 0.10 after the feasibility probe, before any registration.
- Omega 12.5 was dropped after the feasibility probe.
- The Omega window comes from a desk calibration that uses stem-cell data and some secondary sources (see its Limits).
- The coloured noise is a stand-in for an mRNA step, matched on variance, not a mechanistic model.
- Not used: late Saiz data, NG-1/3 arrays, NG-6, embryo movies. Simulation only.

## Resources

CPU only, nice 19, 4 workers, one thread each, no GPU. 30 batches at about 6.5 minutes each with 4 in parallel (feasibility: 384–396 s), so about 50 minutes in all. Timeout 5 h. Output `.../output/benchmarks/lasting-fates-v1`.

## Stop

One run. No change to seed, length, items or limits after any outcome.
