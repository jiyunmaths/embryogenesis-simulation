# Chance or pre-set difference: what decides a cell's fate in this circuit? DRAFT protocol

Claude session, 24 November 2026. **Design record. Registered 24 November as `noise_gain_map_protocol.json`; not run when registered** (`noise_gain_map_build_notes.md` records one limit change; where they differ, the JSON and the runner decide). Proposed version name `noise-gain-map-v1`. It follows
`commitment-speed-v1` (`commitment_speed_assessment.md`), where noise alone gave both lineages in 24 of 24 histories (Kin2 x0.5) while gain alone also sorted cells perfectly.
Those arms cannot say which one decides *which* cell takes which fate when both act, because each history had one noise draw.

## Question

With the same ERK gains and fresh noise, does a cell take the same fate again? The answer is measured over noise strength and gain spread, for three kinetics.
Two separate things are tested: **who** becomes N or G (gain share), and **how many** do (composition).

## What is already known (seen before this draft)

Scripts and outputs: `archive/study-launches/2026-11-24-noise-gain-map/design/`.

- **commitment-speed-v1, end classes, fine level.** Correlation of the fate pattern within a history (N and G indicators):

| Kinetics | Same gains, noise vs none (b, c) | Same noise, gain vs none (a, b) | N count variance / binomial (a, b) |
|---|---:|---:|---|
| none | 0.69 | 0.14 | 0.19, 0.13 |
| Kin2 x0.7 | 0.72 | 0.30 | 0.54, 0.24 |
| Kin2 x0.5 | 0.39 | 0.42 | 0.24, 0.51 |
| vsn1 x2 | 0.76 | 0.26 | 0.09, 0.08 |
| candidate 1 | 0.45 | 0.42 | 0.08, 0.16 |

  The null (other histories) is −0.02 to 0.00. Counts are across histories that differ in both gains and noise, so b mixes the two.
- **Noise strength is uncalibrated.** Linear-noise intrinsic CV of GATA6 at the coexpressing start is 0.54, 0.27, 0.14 at Omega 25, 100, 400 (NANOG 0.26, 0.13, 0.07). The observed log SD within
  double-positive cells is 0.41 (GATA6) and 0.73 (NANOG), including measurement noise. Taken at face value that requires Omega above about 43, but at the coexpressing state found at the reference ligand (CV 0.18) only about 18.
  The bound is soft, and nothing bounds Omega from above. The grid spans 25 to 400 for this reason, and Omega 25 may be outside what the data allow.
- **Numerics at the extremes pass on pilot seeds** (4 histories, kin2 x0.5, none, vsn1 x2 at Omega 25; kin2 x0.5 at 400): projection hits 0.005 (limit 0.05), fine/coarse end difference at most 0.016 (limit 0.03). Only gate values were printed.
- **Estimator.** In a toy with composition fixed per history, the two-way ANOVA intraclass correlation is unbiased at zero gain (mean 0.00, SD 0.02 for 6 gain vectors x 8 replicates) and has SD 0.03 to 0.05 elsewhere.
- **Not fresh.** The same circuit, noise law and start state as commitment-speed-v1, and the forecasts below are informed by its outcomes.

## Design

- **Circuit:** published parameters, A = 0, 16-cell shared pool, start at the published coexpressing state; kinetics switch at t = 0. Noise law, integrator and paired fine/coarse steps from `high_both_progenitor` (noise to t = 60, tail to 300).
- **Kinetics (3):** none, Kin2 x0.5, vsn1 x2. Candidate 1 is left to Codex's `candidate1-subsets` study.
- **Omega (3):** 25, 100, 400. **Gain CV (4):** 0, 0.05, 0.10, 0.20, lognormal, fixed per cell for the whole run. 36 batches.
- **Histories:** 48 per batch = 6 gain vectors x 8 noise replicates. Gain normals are shared across CVs and Omegas, noise streams across all batches (seed 20261205, pilot 20261206; gain [seed, 1, vector], noise [seed, 7, history, cell]).
- **Classes:** published bounds, as before. Fate is the class at t = 300.
- **Gain share (S):** intraclass correlation of the fate over replicates, two-way ANOVA (cells x replicates) within each gain vector, pooled over vectors, summed over the N and G indicators. 0 means noise decides, 1 means gain decides. Undefined if every cell has the same class.
- **Composition (V):** variance of the N count across the 8 replicates of a vector over the binomial variance at that vector's N fraction, averaged over vectors with a fraction between 0.1 and 0.9. Below 1 means the pool holds the count steady.
- **Reported only:** S at t = 60; AUC of gain within history; S by time; both-lineage fraction; T90; share of cells that change class after first committing; replicate agreement with the noise-free fate; intrinsic CV.

## Items (S at t = 300, fine level)

| Item | Rule | Forecast |
|---|---|---:|
| I1 | vsn1 x2, Omega 100, CV 0.10: S ≥ 0.50 | 0.80 |
| I2 | Kin2 x0.5, Omega 100, CV 0.10: S ≤ 0.35 | 0.75 |
| I3 | At the same point, none has larger S than Kin2 x0.5 | 0.80 |
| I4 | Omega 100, CV 0.05: S ≤ 0.50 in all three kinetics | 0.60 |
| I5 | Scaling: S depends on CV·√Omega. Within each diagonal (0.05,100 / 0.10,25), (0.05,400 / 0.10,100 / 0.20,25), (0.10,400 / 0.20,100) the range of S is ≤ 0.15, all three diagonals, in at least two of three kinetics | 0.40 |
| I6 | Kin2 x0.5, CV 0: both lineages (≥ 2 N and ≥ 2 G) in ≥ 75% of histories at every Omega | 0.50 |
| I7 | vsn1 x2, CV 0, Omega 400: both lineages in ≥ 75% | 0.80 |
| I8 | none, CV 0, Omega 400: both lineages in ≤ 25% | 0.85 |
| I9 | Omega 100, CV 0.10: V ≤ 0.5 in all three kinetics | 0.50 |
| I10 | S at Omega 400 exceeds S at Omega 25 for CV 0.10 in all three kinetics | 0.90 |
| checks | every gate passes | 0.88 |

**How the forecasts were set.** If fate follows a latent score mixing gain and noise, a b–c pattern correlation r gives S of about 0.2 at r = 0.39 (Kin2 x0.5) and 0.65 at 0.76 (vsn1 x2). That is a heuristic and not a derivation; it also assumes the noise-free pattern is the gain ranking.
I6 is near even because a one-time 5% spread gave Kin2 x0.5 one lineage in 8 of 8, while continuous noise at Omega 100 gave both in 24 of 24.

## Fixed readings

- **S at a point, conditional on that Omega and CV:** S ≥ 0.65 gain decides which cells; S ≤ 0.35 chance decides; between is mixed. No statement about the embryo, because its Omega and gain spread are unknown.
- **Both I6 and I7:** noise breaks the symmetry without any pre-set difference, across the noise range tested, in these kinetics.
- **I8 holding and I6 or I7 holding:** the switch, rather than noise alone, is what breaks the symmetry in the weak-noise limit.
- **I5 holding:** CV·√Omega is the one number to measure. I5 failing: both must be measured separately.
- **I9:** the shared pool fixes the number even when chance or gain decides the cells. I9 failing: the count is not regulated at that point.
- **A kinetics-dependent answer** (I1 and I2 both holding) means no single reading of the circuit: how the coexpressing state is lost decides how much chance matters.
- None of this identifies a molecule, calibrates Omega, or tests the embryo. A future test of the embryo could use sister-cell fate agreement, which this study does not predict for data.

## Checks

Budget, projection hits and rate, constant last 101 samples, fine/coarse end and t = 60 class fractions (0.03), start residual, deterministic references (Euler against BDF: end ≤ 2e-3 and equal classes; class agreement ≥ 0.99; coarse/fine error ratio 1.7–2.3 when error > 1e-4;
BDF against Radau ≤ 1e-6) for every kinetics at CV 0.20 and one at CV 0; **S at CV 0 within ±0.08 of 0 where defined** (0.06 in the first draft; changed at build from a toy null), in all nine batches (null check); gain normals shared across CVs and replicate identity checked; commitment-speed-v1 code path (Omega 100, seed 20261128, history 0) reproduced bitwise
for one arm; scorer recount of S by a second implementation; completeness; pins and input hashes.

## Open choices (defaults in bold)

1. **Gains fixed for life.** A gain that fluctuates in time (correlation time 10 or 50) sits between chance and pre-set. It is the natural next axis; adding it doubles the cost. Left out.
2. **Noise stops at t = 60.** Embryos do not stop. Kept for comparability; S at t = 60 is reported.
3. **Kinetics: none, Kin2 x0.5, vsn1 x2.** Adding Kin2 x0.7 costs 12 more batches.
4. **6 vectors x 8 replicates.** 12 x 4 gives a similar error and less information on the count.
5. **S by ANOVA** rather than mutual information, so it has a known null. Fine.

## Disclosures

- The design-stage numbers above are post hoc from a scored study. I1–I4 and I9 are largely informed by it, so a high score here is weaker evidence than it looks; I5, I6, I8 and I10 are the fresher ones.
- I have twice set forecasts from a pilot statistic that did not mean what I assumed (D versus commitment). S is checked against a null in this design for that reason.
- Time conversion is not used in any item.
- Not used: late Saiz data, NG-1/3 arrays, NG-6, embryo movies.

## Resources (expected)

CPU only, nice 19, 4 workers, one thread each, no GPU. 36 batches of 48 histories, about 25 to 35 minutes (pilot batches 150 to 215 s). Another session may be running CPU jobs; check the load before launch (the runner does not). Timeout 4 h. Output `.../output/benchmarks/noise-gain-map-v1`.

## Stop

One run. No change to grid, estimator, items or limits after any outcome. Failures are kept and reported.
