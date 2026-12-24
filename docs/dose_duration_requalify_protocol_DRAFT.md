# Requalification of the dose–duration map at tighter integrator tolerances: DRAFT protocol

> **Superseded by registration, 21 November 2026:** `docs/dose_duration_requalify_protocol.json`, with runner
> `benchmarks/stage_response/dose_duration_requalify.py`. The open choices were taken at their defaults: rtol 1e-12
> and atol 1e-14, feasibility timing before registration (disclosed), no third integrator. This draft is kept as the
> design record.

Claude session, 21 November 2026. Draft, not registered, nothing run. Proposed version name
`dose-duration-requalify-v1`. This follows `dose-duration-clamp-v1` (`docs/dose_duration_clamp_assessment.md`), in
which Part C qualified and Part D did not.

## Why this study, and what it can and cannot show

**The failure.** dose-duration-clamp-v1 Part D failed one registered gate: the BDF/Radau normalised path difference
was 1.59e-6 against the 1e-6 limit. Every other Part D gate passed.
- Only one of 264 pairs exceeded the limit: the Radau upper end of the bisection closest to the critical dose (8:8,
  s = 0.843875, d = 46.55).
- Its peak difference came about 5 units after release, as the cells left the slow region near the threshold, where
  integration error is amplified.
- Box labels agreed in all pairs.

**What this study does.** It reruns Part D unchanged except for the integrator tolerances. Integration error, and so
the BDF–Radau difference, should shrink roughly in proportion to rtol, while the amplification near the threshold
stays about the same.

**What it can show:** whether Part D's numbers hold up when integrated accurately enough to pass the registered gate.
**What it cannot show:** it is **not a blind test**. All of v1 Part D's outcomes are known:
- the d* brackets;
- s_crit of about 0.848 and 0.624;
- folds at 0.8472 and 0.6237;
- slopes of −0.69 and −0.66;
- all-or-none conversion.

The forecasts below reflect that knowledge. A qualified result here would qualify the numbers. It would not count as
an independent confirmation of the fold-limited picture.

**Not done, deliberately:**
- The 1e-6 gate is **not** loosened, and no near-threshold exemption is added. Changing a gate after it failed would
  be a rescue.
- The interpretation rules, grids, δ values and the D5 slope window are carried over unchanged, even though D5's
  outcome is known.

## Design (identical to dose-duration-clamp-v1 Part D unless stated)

- **Fixed elements:** the g1_n3_L arm; starts alternating_plus (8:8) and long_plus (5:11); parent states; boxes;
  relaxation 600, follow-up 600, sham to 1300; and segment-end sampling.
- **Grid:** s ∈ {0, 0.25, 0.5, 0.6, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95} × d ∈ {0.25, 0.5, 1, 2, 5, 10, 20, 50, 100, 200,
  600}, both solvers, plus shams: 444 paths.
- **Refinement:** the same rules as v1.
  - duration bisection, geometric, hi/lo ≤ 1.02 or 8 steps;
  - s_crit bisection at d = 600, width ≤ 0.002 or 8 steps;
  - near-critical points at lo_s − δ, δ ∈ {0.003, 0.01, 0.03, 0.1}, each with a d grid and bisection;
  - Radau at every final bracket end.
- **Fold continuation:** unchanged. It is algebraic and does not depend on integrator tolerances; it is recomputed as
  a check.
- **Part C is not rerun:** it qualified.
- **The only change is the integrator tolerances: rtol 1e-12, atol 1e-14** (were 1e-10 and 1e-12), with max_step 1
  unchanged (open choice 1).

## Gates

The same as v1 Part D, with one change forced by the tolerance change:
- BDF/Radau normalised path ≤ **1e-6** (unchanged), over all pairs.
- 0 box disagreements; ligand budget ≤ 1e-9; physical slack ≤ 1e-9; every challenge end sampled; continuation
  residual ≤ 1e-10.
- **Replication becomes a tolerance-consistency check.** Exact replication of v1 paths is no longer possible, because
  the tolerances differ. Instead, the 48 exposure-threshold-v1 paths (both plus starts and solvers: sham; s = 0 at
  d ∈ {0.25, 0.5, 1, 2, 5}; s = 0.25 and 0.5 at d ∈ {5, 20, 100}) must match with identical sample times, identical
  boxes in every readout, and ≤ 1e-6 normalised state.
- The s = 0 refined brackets must overlap exposure-threshold-v1's.
- All paths complete, no failures.

## Readouts

- Everything Part D reported in v1.
- **Tolerance effect:** the max normalised difference between this run's BDF paths and dose-duration-clamp-v1's BDF
  paths with the same task and sample times (grid paths). This estimates v1's integration error.
- **Continuation:** s_f compared with v1 (expected identical to about 1e-9).
- **Path-level diagnostic:** the five largest BDF/Radau pairs, with their time and variable, reported whatever the
  outcome.

## Interpretation, fixed before outcomes

D1–D5 and all-or-none are re-registered with exactly v1's wording and rules (`docs/dose_duration_clamp_protocol.json`,
`interpretation_fixed_before_outcomes`, D items). Added:

- **R1, v1 Part D reproduced:** for every grid s in both starts, this run's refined duration bracket intersects v1's,
  and the s_crit brackets intersect. (Intervals are [lo or 0, hi or ∞], so "never by 600" counts as matching only
  "never by 600".)
- **R2, the v1 gate failure was integration error:** this run's maximum BDF/Radau difference is ≤ 1e-6 and its
  largest pair is ≤ 0.1 × v1's 1.59e-6.

## Draft forecast (to be fixed at registration; not blind, see above)

| Item | p |
|---|---:|
| all numerical gates pass (the study qualifies) | 0.85 |
| R1: v1 Part D brackets reproduced at every grid s and for s_crit | 0.90 |
| R2: largest BDF/Radau pair ≤ 1.6e-7 | 0.75 |
| tolerance-consistency against the 48 v1 paths passes | 0.95 |
| D1: critical dose inside the grid, both starts | 0.95 |
| D2: monotone, both starts | 0.97 |
| D3: 8:8 below 5:11 at every closed s | 0.95 |
| D4: ghost-limited, both starts | 0.90 |
| D5: slope in [−0.65, −0.35], both starts | 0.10 |
| all-or-none every path | 0.97 |

**Reasoning:**
- **D5:** v1 gave −0.69 and −0.66 with the same δ set. Tighter tolerances move the brackets by at most about one
  bisection step, which cannot plausibly shift both slopes into the window.
- **The gate items:** the amplification near the threshold is unchanged. A bisection end could land closer to the
  threshold than in v1, which would amplify integration error further.

## Pre-registration disclosures (draft)

- Every outcome of dose-duration-clamp-v1 is known, including the post hoc diagnostics: the single failing pair, the
  next-largest at 3.9e-7, and the post hoc slopes against s_f.
- While drafting I read v1's per-path solver times (Part D: 699 paths, 53 worker-minutes). No new integration or
  continuation has been run.

## Runner plan (not written)

- A thin wrapper over `benchmarks/stage_response/dose_duration_clamp.py`:
  - set `B.KW = dict(rtol=1e-12, atol=1e-14, max_step=1.)` before the worker pool forks;
  - run only the Part D grid and refinement (empty C configurations);
  - reuse its search, assessment, continuation and interpretation functions.
- New pieces:
  - the tolerance-consistency check against exposure-threshold-v1;
  - the comparison with dose-duration-clamp-v1's Part D brackets (R1) and BDF paths;
  - the top-5 pair diagnostic.
- **Feasibility check before registration** (disclosed, printing only seconds and success): time one free sham and
  one s = 0, d = 5 path at the new tolerances with each solver, to confirm scipy integrates cleanly at rtol 1e-12 and
  to fix the wall-clock limit.
- Tests:
  - the tolerance override reaches the workers;
  - no C tasks are built;
  - R1 and R2 on synthetic inputs;
  - the consistency check on the v1 files (zero difference when comparing v1 with itself).
- Smoke run at short clocks, printing gate booleans only.

## Resources

- About 700 paths.
- At rtol 1e-12, BDF and Radau (both up to order 5) should take roughly 100^(1/5) ≈ 2.5 times longer per path. That
  gives about 130 worker-minutes, about 65–70 min on 2 workers. The feasibility check would firm this up.
- 2 workers, nice 19, single-threaded BLAS, 6 GiB per worker, external hard wall 4 h, no GPU.
- New output directory
  `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/dose-duration-requalify-v1`.

## Limits

- Not blind (see above).
- One arm; noise-free; uncalibrated.
- A pass shows the numbers are robust to integration error at the registered gate. It does not test the model's
  biology.
- If this run fails the gate again, near-threshold amplification would be the likely cause. Any further attempt (for
  example a different gate design) would need its own justification and registration.

## Open choices before registration

1. **Tolerances:** rtol 1e-12 and atol 1e-14 (default), or rtol 1e-11 and atol 1e-13, which is cheaper but leaves
   less margin.
2. **Run the feasibility timing before registering** (default yes; disclosed), or register on the theoretical cost
   estimate alone?
3. **Add a third integrator** (LSODA) on the five largest BDF/Radau pairs as a diagnostic readout, not a gate? Default
   no.
