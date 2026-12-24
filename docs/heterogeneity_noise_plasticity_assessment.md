# Gain heterogeneity and intrinsic noise: assessment of heterogeneity-noise-plasticity-v1

Claude session, 21 November 2026.

- **Protocol:** `docs/heterogeneity_noise_plasticity_protocol.json`, registered before the run.
- **Runner:** `benchmarks/stage_response/heterogeneity_noise_plasticity.py`.
- **Output:** `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/heterogeneity-noise-plasticity-v1`.

**Run:** one run, 19:56–22:15. It covered 1,564 Part H paths and 6 Part N jobs, with no failures.

**Pins:** `archive/study-launches/2026-11-21-heterogeneity-noise-plasticity/registration_pins.json` (39 files). They were checked before launch and after completion, and were unchanged.

**Scoring:** the script was written while the run was in progress and is kept in the session scratchpad.

**Post hoc work:** the sections marked POST HOC were written after the outcomes had been seen. They explain the outcomes; they do not change any registered verdict.

> **Post hoc note (21 Nov, added while drafting `docs/heterogeneity_noise_corrected_protocol_DRAFT.md`).** The single-cell circuit is monotone. The off-diagonal Jacobian signs were the same at 3,000 sampled states: cooperative in the order "G, R, E up and N down", and increasing in u. Cells in a population share F(t) and have u ordered by gain at all times, so their trajectories are ordered by gain. H4's 64/64 (lowest-gain cells convert first) was therefore **forced, not evidence**. So is the no-false-conversions direction of the post hoc H1 split, given that F never fell below its relaxed level. The registered verdicts are unchanged. Point 2 under "What this establishes" should be read with this in mind.

## Verdict

**Both parts qualified.** Every registered numerical gate passed. That includes the redesigned clipping gate: no value of 0.01 or above was ever clipped.

**Interpretation: 7 of 10 items held.** H1, H2 and N5 failed.

**Brier 0.218 over 12 items.** This is the worst score in the recent series. Two failures, H1 and N5, come from how I specified the rules rather than from the model. Both are explained below.

## Gates

### Part H

| Gate | Value | Limit | Pass |
|---|---:|---:|:-:|
| BDF/Radau normalised path, 312 pairs | 4.5e-9 | 1e-6 | yes |
| box disagreements | 0 | 0 | yes |
| ligand budget | 9.3e-12 | 1e-9 | yes |
| physical slack | 0 | 1e-9 | yes |
| every challenge end sampled | yes | – | yes |
| single-cell fold u_f | 0.0277141 (residual 8.1e-14) | \|u_f − 0.027714\| ≤ 1e-5, residual ≤ 1e-10 | yes |
| zero heterogeneity vs requalify-v1, 4 paths | 0 | 1e-8 | yes |
| all paths complete, no failures | yes | – | yes |

### Part N

| Gate | Value | Limit | Pass |
|---|---:|---:|:-:|
| noise-off Euler vs BDF sham at t = 600 | 2.4e-13 (8:8), 1.3e-13 (5:11) | 1e-3 | yes |
| clips from values ≥ 0.01; E clips | 0; 0 | 0; 0 | yes |
| fine/coarse pooled p gap | 0.0062 | 0.05 | yes |
| fine/coarse end-box agreement | 99.98% | ≥ 99% | yes |
| all jobs complete | yes | – | yes |

Clipping touched 1.06% of updates. Of those, 99.7% were G, the rest were N, and none were R or E. All of them started below 0.01, which is G near zero in N-high cells, as the redesigned gate expected.

## Part H: lognormal gain heterogeneity, deterministic

### Item outcomes

| Item | Registered rule (short form) | Outcome | Holds |
|---|---|---|:-:|
| H1 | per-cell rule "G-high iff u_i > u_f", using u at challenge end, accuracy ≥ 0.98 | 0.739 (2,494 / 3,376; 8 excluded as ambiguous) | **no** |
| H2 | CV 0.10: at least 2 intermediate pooled p values over the s grid, in both starts | 8:8 has 5; 5:11 has 1 (p = 0.075 at s = 0.7) | **no** |
| H3 | pool feedback leaves fewer conversions than the relaxed-pool rule predicts, in at least one hold | 67 of 576 hold paths; 101 cells rescued | yes |
| H4 | partial complete-inhibition cases convert the k lowest-gain cells, in ≥ 95% of them | 64 / 64 | yes |
| H5 | CV 0.20: a start-G-high cell loses G-high during relaxation | 16 populations, 40 cells, all 8:8 | yes |

### Pooled conversion under sustained holds (d = 600)

| CV | Start | s 0.5 | 0.7 | 0.8 | 0.85 | 0.9 | 0.95 |
|---|---|---:|---:|---:|---:|---:|---:|
| 0.05 | 8:8 | 1.00 | 0.98 | 0.59 | 0.28 | 0.08 | 0 |
| 0.05 | 5:11 | 1.00 | 0 | 0 | 0 | 0 | 0 |
| 0.10 | 8:8 | 0.98 | 0.56 | 0.22 | 0.09 | 0.05 | 0 |
| 0.10 | 5:11 | 1.00 | 0.075 | 0 | 0 | 0 | 0 |
| 0.20 | 8:8 | 0.84 | 0.19 | 0.03 | 0 | 0 | 0 |
| 0.20 | 5:11 | 0.79 | 0.25 | 0.075 | 0.025 | 0.0125 | 0 |

With homogeneous cells, the critical ERK level is a step: 0.848 for 8:8 and 0.624 for 5:11. Gain heterogeneity turns that step into a graded dose response.

As CV increases, the response spreads in both directions:
- Some cells convert above the homogeneous fold. For example, 5:11 at s = 0.9 converts some cells at CV 0.20.
- Some cells resist below it. 8:8 at s = 0.5 reaches only 0.84 at CV 0.20.

### Pooled conversion under complete inhibition

| CV | Start | d 0.25 | 0.5 | 0.75 | 1 | 1.5 | 2 |
|---|---|---:|---:|---:|---:|---:|---:|
| 0.05 | 8:8 | 0 | 0.15 | 0.98 | 1 | 1 | 1 |
| 0.05 | 5:11 | 0 | 0 | 0 | 1 | 1 | 1 |
| 0.10 | 8:8 | 0 | 0.08 | 0.51 | 0.99 | 1 | 1 |
| 0.10 | 5:11 | 0 | 0 | 0.025 | 1 | 1 | 1 |
| 0.20 | 8:8 | 0 | 0 | 0.15 | 0.82 | 1 | 1 |
| 0.20 | 5:11 | 0 | 0.025 | 0.175 | 0.84 | 1 | 1 |

H4 held in every partial case: when only part of the population converts, the converts are exactly the lowest-gain cells.

### POST HOC: why H1 failed

The registered rule evaluated u_i = g_i·s·F/(F + Kd) using the pool level **at challenge end**. That was a mis-specification on my part, for two reasons:
- When G-high cells convert, they become N-high and add to the pool. F at challenge end reaches up to 2.0 times the relaxed level.
- The fold condition only says when the G-high state exists. It does not say when it is occupied. A cell that has already converted stays N-high once u rises back above u_f, because the circuit is bistable there.

Splitting the 3,376 scored cells by direction (scratchpad script `posthoc_h1.py`):

| Rule | Correct |
|---|---:|
| challenge-end u ≤ u_f predicts not G-high | 43 / 43 |
| challenge-end u > u_f predicts G-high | 2,451 / 3,333 (0.735) |
| relaxed-pool u (equal to the path minimum here) | 3,275 / 3,376 (0.970) |

On the relaxed-pool rule:
- **No false conversions:** no cell with relaxed u > u_f left G-high.
- **All 101 misses run the other way:** each is a cell predicted to convert that stayed G-high to the end of follow-up. These are the same 101 pool-feedback rescues counted by H3.

The per-cell fold rule is therefore exact in its necessary direction. Its failures in the sufficient direction are the pool feedback that H3 measures. The registered H1 verdict stays **false**, and 0.970 is below the registered 0.98 even with the better reference point.

### POST HOC: why H2 failed

The registered s grid has nothing between 0.5 and 0.7, and the 5:11 fold sits at 0.624. At CV 0.10, converting at s = 0.8 requires g ≤ about 0.78, a 2.4 SD event. So only s = 0.7 could be intermediate for 5:11. The design made this outcome nearly forced, and my 0.85 forecast did not account for that. At CV 0.20, 5:11 has 5 intermediate values.

### POST HOC: complete-inhibition curves (observation only, not examined)

In 8:8, heterogeneity shifts the exposure curve later as well as widening it: p at d = 0.75 is 0.98 at CV 0.05 and 0.15 at CV 0.20.

One possible contributor: at CV 0.20, the lowest-gain cells are lost during relaxation (H5), so the denominator is biased toward high gain. This was not checked.

## Part N: chemical Langevin noise, homogeneous cells

### Item outcomes

| Item | Registered rule (short form) | Outcome | Holds |
|---|---|---|:-:|
| N1 | sham p = 0 at ω 1000 and non-decreasing as ω falls, both starts | 8:8: 0, 0, 0.021; 5:11: 0, 0, 0 | yes |
| N2 | s_f + 0.05 at ω 100 gives p > 0 in at least one start | 8:8 0.100 (s 0.90); 5:11 0.247 (s 0.67) | yes |
| N3 | ω 300 complete inhibition has an intermediate p, both starts | 8:8: 0.215, 0.937; 5:11: 0.056, 0.831 | yes |
| N4 | width d(p 0.9) − d(p 0.1) satisfies width(1000) ≤ width(300) ≤ width(100), both starts | 8:8: 0.215, 0.371, 0.603; 5:11: 0.208, 0.440, 0.687 | yes |
| N5 | ω 300 d(p 0.5) below the deterministic bracket midpoint, both starts | 8:8 0.599 vs 0.5725; 5:11 0.893 vs 0.8925 | **no** |

### Pooled conversion

Denominators are summed over 64 populations. Each denominator counts start-G-high cells that are still G-high in the relaxation window.

| Start | ω | Denominator | sham | d 0.5 | 0.75 | 1 | s_f − 0.05 hold | s_f + 0.05 hold |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| 8:8 | 1000 | 512 | 0 | 0.070 | 1.00 | 1.00 | 0.977 | 0 |
| 8:8 | 300 | 511 | 0 | 0.215 | 0.937 | 1.00 | 0.840 | 0.027 |
| 8:8 | 100 | 471 | 0.021 | 0.174 | 0.628 | 0.924 | 0.495 | 0.100 |
| 5:11 | 1000 | 320 | 0 | 0 | 0 | 0.959 | 1.00 | 0 |
| 5:11 | 300 | 320 | 0 | 0 | 0.056 | 0.831 | 0.991 | 0.003 |
| 5:11 | 100 | 320 | 0 | 0 | 0.191 | 0.725 | 0.963 | 0.247 |

Every inhibited branch converted none at d = 0.25 (apart from the ω = 100 8:8 background of 0.023, matching its sham) and all at d ≥ 1.5, in both starts.

Noise blurs the critical ERK level in both directions:
- Some cells convert above the fold (N2).
- Some cells resist below it. 8:8 at s_f − 0.05 falls from 0.98 to 0.49 as ω goes from 1000 to 100.

At ω = 100 the 8:8 population also loses 41 of its 512 start-G-high cells during relaxation alone. That is the noise counterpart of H5. 5:11 loses none.

### POST HOC: why N5 failed

The registered comparison set a d(p = 0.5) value interpolated linearly over the coarse d grid (0.5, 0.75, 1) against the midpoint of the fine deterministic bracket. Those two quantities are not comparable, and the mismatch is mine.

Applying the same interpolation to the noise-free step gives:
- 8:8: 0.625, since p jumps from 0 to 1 between d 0.5 and 0.75.
- 5:11: 0.875.

On that like-for-like basis, ω = 300 gives:
- 8:8: 0.599 (shorter than the noise-free 0.625).
- 5:11: 0.893 (longer than the noise-free 0.875).

The fair reading is that noise widens the exposure curve (N4) without moving its median consistently. In 8:8 it raises p at short exposures (0.07 → 0.22 at d 0.5, ω 1000 → 300) and lowers it at long ones (1.00 → 0.94 at d 0.75). The registered N5 verdict stays **false**.

## What this establishes (qualified)

1. **Heterogeneity and noise both turn the step into a graded response.** In homogeneous deterministic cells, both the critical ERK level and the minimum exposure are sharp steps. Lognormal gain heterogeneity (CV 0.05–0.20) and intrinsic noise (ω 1000 → 100) each make both responses graded. Neither moves the response consistently in one direction; both spread it around the deterministic threshold.
2. **Under heterogeneity, the per-cell fold is the necessary condition.** The relaxed-pool rule had no false conversions. Pool feedback rescues some cells it predicts should convert, and the lowest-gain cells always convert first.
3. **Identity erodes without any challenge.** At CV 0.20, or at ω = 100, some start-G-high cells in the 8:8 start lose G-high during unperturbed relaxation. No 5:11 cell did, in either part.

## Limits

- 16 cells, a shared pool, no space and no receptor uptake.
- Heterogeneity is in ERK gain only. Noise is chemical-Langevin, with Euler clipping at zero.
- The Part H draws (16 per CV) and the Part N populations (64 per ω) set the resolution of the pooled p values. The bootstrap intervals are in `result.json`.
- None of this touches the held-out Saiz data or the reserved Kim-Yip arrays.
