# Dose–duration map and ligand clamp: assessment of dose-duration-clamp-v1

> **Update, 21 November 2026:** Part D was requalified in a separately registered study, dose-duration-requalify-v1
> (`docs/dose_duration_requalify_assessment.md`). At rtol 1e-12, every registered gate passed (largest BDF/Radau pair
> 1.8e-8), and every Part D bracket below was reproduced exactly. This v1 run remains not qualified as recorded; the
> Part D numbers are qualified through the requalification run.

Claude session, 21 November 2026. Protocol: `docs/dose_duration_clamp_protocol.json` (registered before the run).
Runner: `benchmarks/stage_response/dose_duration_clamp.py`. Output:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/dose-duration-clamp-v1`.

**Run:** one run, 16:23–17:01, 1,011 paths, no failures.

**Pins:** `archive/study-launches/2026-11-21-dose-duration-clamp/registration_pins.json` (84 files), checked before
launch and after completion, unchanged.

**Scoring:** the script was written while the run was in progress and is kept in the session scratchpad.

## Verdict

**Part C (clamp): qualified. Part D (dose–duration): NOT qualified. The study as a whole is not qualified.**

Part D failed one registered gate. The largest BDF/Radau normalised path difference was **1.59e-6**, against the
1e-6 limit. Every other Part D gate passed:
- 0 box disagreements over 264 pairs;
- budget 2.1e-12, slack 5.8e-16;
- every challenge end sampled;
- continuation residual ≤ 9.4e-14;
- replication of 48 exposure-threshold-v1 paths with zero difference;
- the s = 0 brackets overlap v1's.

The failure is preserved. Part D's outcomes below are **unqualified and descriptive only**. Any requalification of
Part D needs a separately registered study; no rescue is applied here.

**Brier 0.129 over 13 items.** The worst item was "all numerical gates pass" (p = 0.80, outcome 0).

## Gates

| Gate | Part D | Part C | Limit |
|---|---:|---:|---:|
| BDF/Radau normalised path | **1.59e-6 (fail)**, 264 pairs | 4.3e-8, 139 pairs | 1e-6 |
| box disagreements | 0 | 0 | 0 |
| ligand budget, unclamped segments | 2.1e-12 | 1.2e-13 | 1e-9 |
| clamped pool drift | – | 0 | 1e-12 |
| physical slack | 5.8e-16 | 0 | 1e-9 |
| challenge ends sampled | yes | yes | – |
| all grid paths, no failures | yes | yes | – |
| continuation residual | 9.4e-14 | – | 1e-10 |
| replication, 48 paths | 0.0 | – | 1e-8 |
| consistency with v1 at s = 0 | overlap, both starts | – | – |

**Where the failure is (post hoc diagnostic, not a rescue).** Exactly 1 of the 264 Part D pairs exceeds 1e-6. It is
the Radau run at the upper end of the duration bisection closest to the critical dose: 8:8, s = 0.843875,
d = 46.55.
- The peak difference is at t = 652, about 5 units after release, in an N-high cell's N.
- That is when the converting cells leave the slow region near the threshold, where small solver differences are
  amplified.
- The next-largest pair is 3.9e-7. Box labels agree in all pairs, so no c or p readout differs between solvers.

## Part D: dose–duration map (unqualified, descriptive)

Minimum durations of ERK inhibition (refined BDF brackets; ERK activation × s; uncalibrated units, GATA6 decay
time = 1):

| s | 8:8 d* | 5:11 d* |
|---:|---:|---:|
| 0 | 0.569–0.576 | 0.888–0.897 |
| 0.25 | 0.771–0.780 | 1.311–1.325 |
| 0.5 | 1.340–1.354 | 3.864–3.920 |
| 0.6 | 1.915–1.936 | 13.25–13.40 |
| 0.7 | 3.301–3.349 | never by 600 |
| 0.75 | 4.859–4.929 | never by 600 |
| 0.8 | 8.781–8.877 | never by 600 |
| 0.85, 0.9, 0.95 | never by 600 | never by 600 |

**Critical dose** (bisection at d = 600, width 0.0016):
- 8:8: s_crit in (0.8469, 0.8484). About 15% ERK reduction, held long enough, converts.
- 5:11: s_crit in (0.6234, 0.6250). At least about 38% reduction is needed.
- At hi_s, both starts stay G-high and stationary through the 600-unit hold.

**Fold of the inhibited G-high state** (reduced two-group continuation, located to 1e-5):
- 8:8: s_f = 0.84722. 5:11: s_f = 0.62372.
- Each is within 0.0005 of its s_crit midpoint (0.84766, 0.62422), so the registered class is **ghost-limited** in
  both.
- The full 65-variable Jacobian showed no within-group instability before the fold.

**Near-critical scaling:**
- At δ = s_crit,mid − s from about 0.004 to 0.1, d* rose from about 4.7 to about 46 in both starts.
- The registered fitted slopes were **−0.69 (8:8) and −0.66 (5:11)**, just outside the window [−0.65, −0.35]. D5 does
  not hold.

**Delayed commitment again.** At every refined threshold c = 0 and p = 1: the cells are in neither box at challenge
end and commit after release. c = 1 needed much longer pulses, for example d ≥ 5 at s = 0 and d ≥ 100 at s = 0.844
(8:8).

## Part C: ligand clamp (qualified)

| Configuration | Pool | Minimum duration bracket |
|---|---:|---:|
| own clamp, 8:8 | frozen at 0.0676 | 0.5703–0.5781 |
| own clamp, 5:11 | frozen at 0.0929 | 0.8906–0.8984 |
| map, 8:8 start | 0.055 | no G-high state survives relaxation (denominator 0) |
| map | 0.0676 (F88) | 0.5703–0.5781 |
| map | 0.075 | 0.7031–0.7109 |
| map | 0.080 | 0.7734–0.7813 |
| map | 0.085 | 0.8281–0.8359 |
| map | 0.0929 (F511) | 0.8906–0.8984 |
| map | 0.100 | 0.9375–0.9453 |
| map | 0.110 | 0.9922–1.0000 |
| swap, 5:11 start | F88 | 0.5703–0.5781 |
| swap, 5:11 start | F511 | 0.8906–0.8984 |

**Reading:**
- **Freezing the pool at its own pre-challenge value leaves the threshold unchanged:** identical to v1's free-pool
  brackets, and overlapping this study's free brackets. The pool's dynamic response during and after the pulse
  changes d* by less than the 0.008 resolution.
- **The threshold rises steadily with the clamped pool level.** Below a level between 0.055 and 0.0676, the G-high
  state does not exist at all.
- **Swapping pools swaps thresholds exactly.** A 5:11 start clamped at the 8:8 pool behaves like an 8:8 start, and
  vice versa.
- **The composition dependence of the minimum exposure therefore comes entirely through the static pool level** that
  the G-high cells relax to. The fraction explained is 1.001.

## Registered interpretation

| Item | Outcome |
|---|---|
| D1, critical dose inside the grid | holds: hi_s = 0.8484 and 0.6250, both persistent G-high |
| D2, monotone dose–duration | holds in both starts |
| D3, 8:8 below 5:11 at every closed s (0, 0.25, 0.5, 0.6) | holds; also s_crit(8:8) > s_crit(5:11), non-overlapping |
| D4, fold correspondence | ghost-limited in both starts |
| D5, ghost scaling slope in [−0.65, −0.35] | does not hold (−0.69, −0.66) |
| all-or-none | holds in every path; no cell ended in neither box |
| C1, d* non-decreasing in the clamped level | holds |
| C2, static level accounts for the composition effect | holds (same order, non-overlapping, fraction 1.001) |
| C3, swap matches map at both levels | holds (identical brackets) |
| C4, dynamic pool feedback changes d* | does not hold: own-clamp brackets overlap free brackets in both starts |

The D items are recorded as registered outcomes but carry no qualification, because Part D failed a gate.

## Forecast

| Item | p | Outcome | (p − o)² |
|---|---:|:-:|---:|
| replication gate passes | 0.95 | 1 | 0.0025 |
| D1: critical dose inside the grid, both starts | 0.75 | 1 | 0.0625 |
| D2: monotone, both starts | 0.85 | 1 | 0.0225 |
| D3: 8:8 below 5:11 at every closed s | 0.75 | 1 | 0.0625 |
| s_crit(8:8) > s_crit(5:11), non-overlapping | 0.65 | 1 | 0.1225 |
| D4: ghost-limited, both starts | 0.45 | 1 | 0.3025 |
| D5: slope in range, both starts | 0.35 | 0 | 0.1225 |
| all-or-none every path | 0.90 | 1 | 0.0100 |
| C1: map monotone in F | 0.80 | 1 | 0.0400 |
| C2: static level accounts for composition | 0.60 | 1 | 0.1600 |
| C3: swap matches map at both levels | 0.90 | 1 | 0.0100 |
| C4: dynamic feedback for some start | 0.35 | 0 | 0.1225 |
| all numerical gates pass, both parts | 0.80 | 0 | 0.6400 |
| **Brier** | | | **0.129** |

## Post hoc observations (not registered; descriptive only)

**Scaling measured against the fold.** Using s_f from the continuation (precise to 1e-5) instead of the s_crit
midpoint (uncertain by ±0.0008, which is 20% of the smallest δ):
- the local slopes move from −0.57 (8:8) and −0.54 (5:11) for the closest pair toward −0.79 and −0.75 for the
  farthest;
- d* = A·δ^(−1/2) + d0 fits all four points to within 1.3% (8:8) and 4.1% (5:11), with A = 2.9 and 2.5 and
  d0 = −4.6 and −3.0.

This is consistent with saddle-node ghost passage that is not yet asymptotic over the registered δ range. The
registered D5 test still failed.

**The fold is a single-cell property.**
- At the fold, the G-high group's state is G ≈ 1.80, N ≈ 0.20 in both compositions.
- The pool barely moves along the branch (0.0676 and 0.0930).
- So composition sets s_f only through the pool level. A higher pool means more ERK input, so a stronger inhibition
  is needed to reach the same cell-level fold.
- The fold state happens to sit at the corner of the G-high box (G ≥ 1.80, N ≤ 0.20). The box thresholds were fixed
  in earlier studies for other reasons, so this looks like a coincidence. It does mean that "G-high" in this arm sits
  just inside the region where inhibition can make the state disappear.

**What the two parts say together.** Within this arm, the plasticity window is governed by one cell-level fold whose
position along the inhibition axis is set by the ligand level:
- the minimum exposure at complete inhibition (0.57 vs 0.89);
- the critical inhibition level (0.85 vs 0.62);
- the clamp map (d* rising with F, no G-high state at F = 0.055).

This was the reading proposed after exposure-threshold-v1. It is now supported directly by the qualified clamp
result, and descriptively by the unqualified dose map.

**Embryo comparison (qualitative only).** The model's G-high state can be converted by sustained ERK reduction of
only about 15% in the 8:8 composition. The minimum duration grows without bound as the reduction approaches that
level. The embryo's dose-response to partial FGFR/MEK inhibition has not been compared quantitatively here.
Calibration is still missing for time and for the ERK scale.

## Limits

- One arm; noise-free, no space, division or stage. All-or-none conversion is structural.
- Uncalibrated time and ERK scale.
- The fold uses the exchangeable two-group reduction.
- Part D is unqualified (solver gate).
- The post hoc scaling fit is not a registered test.

## Possible follow-ups (none registered)

1. **Requalify Part D** in a separately registered study with tighter integrator tolerances (for example rtol 1e-12)
   and the same grids and rules. This would be a new version, not a rescue of v1.
2. **Noise or cell heterogeneity:** graded conversion within a start would then be possible, and the fold-limited
   picture predicts which cells convert first (those with the least ERK input).
3. **Stage dependence:** whether the pool level, and hence s_f, drifts with time or cell number, which would give a
   closing window.
