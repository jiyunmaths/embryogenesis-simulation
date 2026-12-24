# Requalification of the dose–duration map: assessment of dose-duration-requalify-v1

Claude session, 21 November 2026. Protocol: `docs/dose_duration_requalify_protocol.json` (registered before the
run). Runner: `benchmarks/stage_response/dose_duration_requalify.py`. Output:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/dose-duration-requalify-v1`.

**Run:** one run, 18:17–19:04, 699 paths, no failures.

**Pins:** `archive/study-launches/2026-11-21-dose-duration-requalify/registration_pins.json` (356 files), checked
before launch and after completion, unchanged.

**Scoring:** the script was written while the run was in progress and is kept in the session scratchpad.

## Verdict

**Qualified.** At rtol 1e-12 and atol 1e-14, every registered gate passed, including the unchanged 1e-6 BDF/Radau
gate that dose-duration-clamp-v1 Part D failed.

**Brier 0.012 over 10 items.** This was not a blind test (see the protocol): the forecasts were made knowing v1's
outcomes.

**Every refined duration bracket and both s_crit brackets are identical to dose-duration-clamp-v1's.** The
bisection took the same path at both tolerance settings. The Part D numbers reported in
`docs/dose_duration_clamp_assessment.md` are therefore now qualified, with this study as the qualifying run.

## Gates

| Gate | Value | Limit | Pass |
|---|---:|---:|:-:|
| BDF/Radau normalised path, 264 pairs | 1.80e-8 | 1e-6 | yes |
| box disagreements | 0 | 0 | yes |
| ligand budget | 1.75e-12 | 1e-9 | yes |
| physical slack | 4.8e-17 | 1e-9 | yes |
| every challenge end sampled | yes | – | yes |
| continuation residual | 9.4e-14 | 1e-10 | yes |
| tolerance consistency, 48 exposure-threshold-v1 paths | 2.8e-9, 0 box disagreements | 1e-6, 0 | yes |
| s = 0 brackets overlap exposure-threshold-v1 | both starts | – | yes |
| all paths complete, no failures | 699 / 0 | – | yes |

## What changed with the tolerance

**The largest BDF/Radau pair** is still the near-critical run (8:8, s = 0.843875, d = 46.55, about 5 units after
release, the same N-high cell's N). It fell from 1.59e-6 to 1.80e-8, about 88× smaller. The next four pairs are all
≤ 1.7e-8, at near-critical holds and bracket ends.

**Tolerance effect:** across 222 BDF grid paths, this run differs from v1's BDF paths by at most 2.3e-8 (worst at
8:8, s = 0.75, d = 5). v1's BDF paths were already accurate. The v1 excess came from the Radau run at the one
near-critical bracket end, at the looser tolerance.

**Continuation:** s_f is identical to v1's, 0.8472176 (8:8) and 0.6237207 (5:11), as expected for an algebraic
computation.

## Registered interpretation

| Item | Outcome |
|---|---|
| D1, critical dose inside the grid | holds: s_crit in (0.8469, 0.8484) for 8:8 and (0.6234, 0.6250) for 5:11, both persistent G-high at hi_s |
| D2, monotone dose–duration | holds in both starts |
| D3, 8:8 below 5:11 at every closed s (0, 0.25, 0.5, 0.6) | holds; s_crit(8:8) > s_crit(5:11), non-overlapping |
| D4, fold correspondence | ghost-limited in both starts (\|s_crit,mid − s_f\| = 0.00044 and 0.00050) |
| D5, scaling slope in [−0.65, −0.35] | does not hold (−0.690, −0.655, unchanged) |
| all-or-none | holds in every path; no cell ended in neither box |
| R1, v1 Part D reproduced | holds; every bracket identical |
| R2, the v1 gate failure was integration error | holds: 1.80e-8 ≤ 0.1 × 1.59e-6 |

## Forecast

| Item | p | Outcome | (p − o)² |
|---|---:|:-:|---:|
| all numerical gates pass | 0.85 | 1 | 0.0225 |
| R1: v1 Part D reproduced | 0.90 | 1 | 0.0100 |
| R2: largest pair ≤ 0.1 × prior | 0.75 | 1 | 0.0625 |
| tolerance consistency passes | 0.95 | 1 | 0.0025 |
| D1 | 0.95 | 1 | 0.0025 |
| D2 | 0.97 | 1 | 0.0009 |
| D3 | 0.95 | 1 | 0.0025 |
| D4 | 0.90 | 1 | 0.0100 |
| D5 | 0.10 | 0 | 0.0100 |
| all-or-none | 0.97 | 1 | 0.0009 |
| **Brier** | | | **0.012** |

## What is now established (qualified)

In the g1_n3_L arm, noise-free 16-cell shared pool, uncalibrated units:

1. **Minimum exposure, by ERK level and cell mix:**

   | s | 8:8 d* | 5:11 d* |
   |---:|---:|---:|
   | 0 | 0.57 | 0.89 |
   | 0.25 | 0.78 | 1.32 |
   | 0.5 | 1.35 | 3.9 |
   | 0.6 | 1.9 | 13.3 |
   | 0.7 | 3.3 | never by 600 |
   | 0.75 | 4.9 | never by 600 |
   | 0.8 | 8.8 | never by 600 |

2. **Critical ERK level:** 0.848 (8:8) and 0.624 (5:11). Weaker inhibition never converts.

3. **The critical level sits at the fold of the inhibited G-high state** (within 0.0005) in both mixes. The G-high
   identity is lost because its steady state stops existing under inhibition, not because of where the basin
   boundary lies.

4. **Near the fold the minimum duration diverges.** The registered power-law window [−0.65, −0.35] was missed
   (fitted −0.69 and −0.66). The post hoc analysis in the dose-duration-clamp assessment (local slopes tending to
   about −0.55 nearest the fold; A·δ^(−1/2) + d0 fitting within 1–4%) is consistent with ghost passage over a δ
   range that is not yet asymptotic. It remains post hoc.

5. **From the qualified clamp part of dose-duration-clamp-v1:** the cell mix acts only through the static pool level
   (fraction 1.001; swapping pools swaps thresholds exactly). The pool's dynamic response does not matter.

## Limits

- Not blind.
- One arm; noise-free, no space, division or stage.
- Uncalibrated time and ERK scale.
- The fold uses the exchangeable two-group reduction (the full-Jacobian check found no within-group instability
  before it).

## Possible follow-ups (none registered)

1. **Noise or heterogeneity:** graded conversion. The fold-limited picture predicts that cells with the lowest ERK
   input, or the least GATA6 margin above the fold state (G ≈ 1.80, N ≈ 0.20), convert first.
2. **Stage dependence:** whether the pool level, and with it s_f, drifts with time or cell number, giving a closing
   window.
3. **A blind test of the ghost law:** register δ points much closer to s_f (for example 1e-4 to 1e-2), with the fit
   against s_f from continuation rather than the s_crit midpoint, before running.
