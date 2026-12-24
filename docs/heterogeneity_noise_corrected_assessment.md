# Corrected heterogeneity and noise rules: assessment of heterogeneity-noise-corrected-v1

Claude session, 22 November 2026.

- **Protocol:** `docs/heterogeneity_noise_corrected_protocol.json`, registered 21 Nov before the run. The draft and its pre-registration changes are in `docs/heterogeneity_noise_corrected_protocol_DRAFT.md`.
- **Runner:** `benchmarks/stage_response/heterogeneity_noise_corrected.py`, which wraps the pinned v1 runner. Tests: `tests/test_heterogeneity_noise_corrected.py`.
- **Output:** `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/heterogeneity-noise-corrected-v1`.

**Run:** one run, 21 Nov about 23:24 to 22 Nov 02:31 (11,182 s wall). It covered 1,204 Part H paths, 6 Part N jobs and 2 noise-free jobs, with no failures. It ran at nice 19 on 2 workers with no GPU.

**Pins:** `archive/study-launches/2026-11-21-heterogeneity-noise-corrected/registration_pins.json` (42 files). They were checked before launch and after completion, and were unchanged.

**Scoring:** the script was written at registration, before the run, and is kept in the session scratchpad.

**Not a blind test.** The rules and forecasts were written after v1's outcomes, to correct rules I had mis-specified there. H1c is a consistency item: monotonicity forces it whenever F stays at or above its relaxed level. It is reported apart from the informative items.

**Post hoc work:** the sections marked POST HOC were written after the outcomes had been seen. They explain the outcomes; they do not change any registered verdict.

## Verdict

**Both parts qualified.** Every registered numerical gate passed, including the four new ones: the monotone sign pattern, race sanity, the reference bracket and the noise-free step.

**Interpretation: 4 of 7 items held.**

- **Held:** H1c (consistency), H1r (race predictor), H2r (graded response) and N5m (monotone in noise).
- **Failed:** H1a (relaxed-reference accuracy 0.960, below 0.98), N5c (noise shortens both starts) and N5L (5:11 longer at ω 300).

**Brier 0.092 over 9 items, or 0.104 without H1c.** v1 scored 0.218. The largest penalties came from the two 0.50 forecasts (H1r and N5L) and from N5m at 0.55.

## Gates

### Part H

| Gate | Value | Limit | Pass |
|---|---:|---:|:-:|
| BDF/Radau normalised path, 240 pairs | 3.8e-9 | 1e-6 | yes |
| box disagreements | 0 | 0 | yes |
| ligand budget | 7.0e-12 | 1e-9 | yes |
| physical slack | 0 | 1e-9 | yes |
| every challenge end sampled | yes | – | yes |
| single-cell fold u_f | 0.0277141 (residual 8.1e-14) | \|u_f − 0.027714\| ≤ 1e-5, residual ≤ 1e-10 | yes |
| zero heterogeneity vs requalify-v1, 4 paths | 0 | 1e-8 | yes |
| sign pattern, 10,000 random states | 0 violations; 0 e violations; d rhs/de on G, N, R exactly 0 | 0 | yes |
| sign pattern, 4,990,464 path states | 0 violations | 0 | yes |
| race sanity: lone cells above u_f·e^0.005 stay in the box | 39 of 39 stay | all | yes |
| all paths complete, no failures | yes | – | yes |

### Part N

| Gate | Value | Limit | Pass |
|---|---:|---:|:-:|
| deterministic limit (Euler vs BDF sham at t = 600) | 2.4e-13 (8:8), 1.3e-13 (5:11) | 1e-3 | yes |
| reference bracket equals requalify-v1 | exact | exact | yes |
| clipping from values ≥ 0.01 | 0 (fraction of updates clipped 1.05%, almost all G) | 0 | yes |
| E clips | 0 | 0 | yes |
| fine vs coarse pooled p | max gap 0.0059 | 0.05 | yes |
| fine vs coarse end boxes | 99.98% agree | ≥ 99% | yes |
| noise-free step | 0 at d ≤ 0.55 and 1 at d ≥ 0.60 (8:8); 0 at d ≤ 0.85 and 1 at d ≥ 0.90 (5:11) | as registered | yes |

## Part H: items

The scored set is every CV > 0 BDF hold path. The "zone" is the denominator cells with u_i0 ≤ 1.01·u_f.

| Item | Result | Threshold | Holds |
|---|---|---|:-:|
| H1c (a): false conversions (scored cell with u_i0 > u_f out of G-high at challenge end) | 0 | 0 | yes |
| H1c (b): rescued zone cells with challenge-end u ≤ u_f | 0 | 0 | yes |
| min over challenges of F/F_relaxed | 1.0 | reported | – |
| H1a: accuracy of "G-high iff u_i0 > u_f" | 4,689 / 4,883 = 0.960 | ≥ 0.98 | **no** |
| H1r: race balanced accuracy over 2,221 zone cells | 0.981 (rescued recall 192/194 = 0.990; converted recall 1,970/2,027 = 0.972) | ≥ 0.80 | yes |
| H2r: intermediate pooled p over the s grid at CV 0.10 | 7 (8:8), 6 (5:11) | ≥ 2 in both | yes |

Reported, not scored:

- **Forced rescue order:** 134 paths had a partial rescue. In all 134 the highest-gain zone cell was rescued. This is forced by monotonicity and is not evidence.
- **v1's challenge-end rule on these data:** accuracy 0.613 over 4,934 cells (16 excluded as ambiguous). The fresh grid sits closer to the fold than v1's did, so the old rule does even worse. This confirms that v1's H1 failure came from where that rule took its reference point.

**Rescue zone by CV (BDF holds, pooled over s):**

| CV | Zone cells | Rescued | Fraction |
|---:|---:|---:|---:|
| 0.05 | 990 | 73 | 7.4% |
| 0.10 | 755 | 65 | 8.6% |
| 0.20 | 476 | 56 | 11.8% |

Wider gain spread puts fewer cells near the fold but rescues a larger share of them.

**Pooled p of sustained holds, CV 0.10 (follow-up end, N-high among denominator cells):**

| s | 0.5 | 0.55 | 0.6 | 0.65 | 0.7 | 0.8 | 0.85 | 0.9 | 0.95 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 8:8 | 1.000 | 0.972 | 0.849 | 0.726 | 0.566 | 0.170 | 0.104 | 0.047 | 0 |
| 5:11 | 0.963 | 0.800 | 0.563 | 0.300 | 0.125 | 0.013 | 0 | 0 | 0 |

At CV 0.20 both curves start below 1 at s = 0.5 (0.871 and 0.803). The widest-gain cells sit above the fold even at half ERK.

### POST HOC: why H1a failed again and H1r passed

All 194 H1a misses are cells below the fold that stayed G-high, which are pool rescues. That has to be so, because there were no false conversions. The relaxed-reference rule is a lower bound on survival. Its accuracy depends on how much of the population sits in the band just below the fold, where pool feedback can still rescue. v1's post hoc accuracy of 0.970 used v1's grid. This grid puts more holds between s 0.55 and 0.9, so more cells fall in that band and accuracy drops to 0.960. I set H1a's 0.25 forecast for that reason, and the threshold was meant to be hard.

The race predictor reproduces those rescues almost exactly. The registered note expected it to **under**-predict rescue, because the lone cell does not feel the rising pool. The errors run the other way: 57 converted cells were predicted rescued, and only 2 rescued cells were predicted converted.

A likely cause, **untested:** the predictor switches a converting cell's production to the N-high level at the moment it leaves the box. A real cell's N, and so its ligand output, climbs over time after it exits. The predicted pool therefore rises too early and rescues too many later cells. If this matters for a future study, the fix to test is a delayed or ramped production switch.

H1r tests this particular predictor. It does not settle how predictable pool feedback is in general.

## Part N: items

Classification compares the bootstrap 95% CI of d50 with the requalify-v1 noise-free bracket: [0.56939, 0.57559] for 8:8 and [0.88769, 0.89735] for 5:11.

| Start | ω | d50 | 95% CI | 10–90 width | sham p | class |
|---|---:|---:|---|---:|---:|---|
| 8:8 | 1000 | 0.5771 | [0.5726, 0.5817] | 0.140 | 0 | indistinguishable |
| 8:8 | 300 | 0.5851 | [0.5750, 0.5964] | 0.252 | 0 | indistinguishable |
| 8:8 | 100 | 0.6966 | [0.6742, 0.7296] | 0.495 | 0.006 | **longer** |
| 5:11 | 1000 | 0.9015 | [0.8936, 0.9084] | 0.152 | 0 | indistinguishable |
| 5:11 | 300 | 0.9065 | [0.8929, 0.9177] | 0.255 | 0 | indistinguishable |
| 5:11 | 100 | 0.9125 | [0.8897, 0.9333] | 0.426 | 0 | indistinguishable |

No bootstrap resample lacked a crossing.

| Item | Result | Holds |
|---|---|:-:|
| N5c: both starts shorter at ω 300 | both indistinguishable | **no** |
| N5L: 5:11 longer at ω 300 | indistinguishable (CI lower end 0.8929 < 0.8974) | **no** |
| N5m: d50 defined at every ω and monotone in each start | 8:8 0.577 → 0.585 → 0.697; 5:11 0.901 → 0.907 → 0.913 | yes |

### POST HOC: what Part N shows

Intrinsic noise mainly **widens** the dose-duration curve. It barely moves its midpoint. The 10–90 width grows about 3.5-fold in 8:8 (0.14 to 0.49) and about 2.8-fold in 5:11 (0.15 to 0.43) as ω falls from 1000 to 100. The noise-free curve is a step narrower than one grid cell (0.05).

Every d50 point estimate sits on the long side of its bracket, and all of them rise as noise grows. The rise is resolved only for 8:8 at ω 100, where the curve is strongly skewed: about 2% of populations convert after a 0.30 pulse, while about 1% still resist at 1.2.

So, within this model, noise does not make cells convert after shorter inhibition. Its main effect is to blur which pulse length converts a given population, with a small and mostly unresolved delay. v1's ω 300 estimates (0.599 and 0.893, from a coarse grid) are compatible with these finer ones within that grid's resolution. The opposite-direction claim drafted after v1 (8:8 shorter, 5:11 longer) is not supported.

N5m holding is weak evidence. With three points per start and a common upward drift, monotonicity was likely, though I forecast it at only 0.55.

## Forecast

| Item | p | Outcome | (p − o)² |
|---|---:|:-:|---:|
| H1c corrected fold rule (consistency) | 0.97 | 1 | 0.0009 |
| H1a accuracy ≥ 0.98, relaxed reference | 0.25 | 0 | 0.0625 |
| H1r race balanced accuracy ≥ 0.80 | 0.50 | 1 | 0.2500 |
| H2r graded response at CV 0.10 | 0.85 | 1 | 0.0225 |
| N5c noise shortens both starts at ω 300 | 0.10 | 0 | 0.0100 |
| N5L 5:11 longer at ω 300 | 0.50 | 0 | 0.2500 |
| N5m d50 monotone in ω | 0.55 | 1 | 0.2025 |
| Part H gates pass | 0.90 | 1 | 0.0100 |
| Part N gates pass | 0.85 | 1 | 0.0225 |
| **Brier** | | | **0.092** (0.104 without H1c) |

## What this establishes

1. **Survival above the fold is exact. Survival below it is predictable.** Within this 16-cell shared-pool model with lognormal ERK gain, every cell with relaxed u above the single-cell fold stays G-high under sustained partial inhibition. Below the fold, a few cells are rescued by the pool, which rises as their lower-gain neighbours convert. A crude race over lone-cell exit times predicts which ones with 0.98 balanced accuracy. The first statement is forced by monotonicity, given that F never fell below its relaxed level. The second is a real, if post hoc-designed, result.
2. **Sustained partial inhibition gives a graded population response**, with 6–7 intermediate fractions at CV 0.10. Its curve is set by where the gain distribution sits relative to the fold.
3. **Intrinsic noise broadens the complete-inhibition dose-duration curve** about threefold between ω 1000 and 100. It shifts d50 slightly longer, resolved only for 8:8 at ω 100. It does not shorten d50.

## Limits

- **Model scope:** 16 cells, a shared pool, no space and no receptor uptake. Heterogeneity is in ERK gain only. Noise is chemical-Langevin with zero clipping (1.05% of updates, all from values below 0.01).
- **Not blind:** the rules were rewritten after v1's outcomes. H1r, H2r and the Part N grid were designed knowing v1.
- **One predictor:** the race result is for this one predictor, whose bias runs opposite to the registered expectation.
- **No held-out data used:** this study used no held-out Saiz data, no reserved NG-1/3 arrays and no quarantined NG-6.
