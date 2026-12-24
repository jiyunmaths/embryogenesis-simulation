# Dose–duration map and ligand clamp under strong NANOG self-activation: DRAFT protocol

> **Superseded by registration, 21 November 2026:** `docs/dose_duration_clamp_protocol.json`, with runner
> `benchmarks/stage_response/dose_duration_clamp.py`. The open choices were taken at their defaults: one study with
> per-part qualification, minus starts dropped, Radau on every grid path, near-critical points included. The
> registered protocol holds the exact rules, forecast and smoke-run disclosures; this draft is kept as the design
> record.

Claude session, 21 November 2026. Draft, not registered, nothing run. Proposed version name `dose-duration-clamp-v1`.
This follows `exposure-threshold-v1` (`docs/exposure_threshold_assessment.md`), follow-ups 1 and 2.

## Why this study

exposure-threshold-v1 (qualified) found, for the g1_n3_L arm:
- a finite minimum duration of complete ERK inhibition: d* ≈ 0.57 GATA6 decay times in 8:8 starts and ≈ 0.89 in
  5:11 starts, with non-overlapping brackets;
- ERK × 0.5 and × 0.25 both converted every G-high cell by d = 5.

Two questions are left open:
1. **Dose.** Is there an ERK level below 1 at which conversion never happens, however long the hold? How does d*
   grow as inhibition weakens? Model theory gives a concrete prediction:
   - The G-high state of the inhibited system should disappear at a fold s_f.
   - Below the fold, the passage time through the fold's "ghost" should diverge as (s_f − s)^(−1/2).
   - Conversion can also survive above the fold if the inhibited G-high state lies outside the uninhibited G-high
     basin. In that case d* diverges only logarithmically, at a dose s_crit > s_f.
   - Which case holds says whether the G-high state's robustness is set by a fold or by its basin geometry.
2. **Why composition matters.** The post hoc reading in v1 was that the 5:11 starts have more N-high cells feeding the
   pool, so more ligand supports G after release. Two parts of the pool could carry the effect: its **level** before
   the challenge (0.0676 in 8:8, 0.0929 in 5:11) and its **dynamic response** during and after the pulse. A clamp
   separates them.

## Facts checked while drafting (code and v1 files, no new runs)

- **Pool equation:** dF/dt = mean production − kdf·F, with no receptor uptake (`embryo/network_formation.py`,
  `MeanLigandCircuit`). A clamp sets dF/dt = 0 and zeroes the matching Jacobian row. While clamped, the 16 cells are
  fully decoupled: each cell's fate depends only on its own state and the clamped F.
- **Plus and minus starts are permutations of each other:** sorted cell states differ by ≤ 1.1e-16 and the pools are
  identical, for both solvers. In this space-free pool they are the same run twice, which is why v1's plus and minus
  agreed at every d.
- **Pre-challenge pools** (BDF sham at t = 600, from v1 readouts): F88 = 0.0676149419748146 (8:8),
  F511 = 0.09285577806780534 (5:11).
- **v1 path cost:** BDF about 3 s and Radau about 8 s per path, at every d up to 100.
- **During complete inhibition (ERK × 0) the ligand has no effect on the cell.** F can matter only through the cell's
  state at onset and through the pool after release. The pool time scale 1/kdf ≈ 12 is long compared with d* < 1.

## Arm and fixed elements

- g1_n3_L only (Kag2 = 0.55, vsn2 = 3, Kaf = 10.388), the published receptor law, and the 16-cell shared pool.
- Same parent states, boxes, 600-unit relaxation, 600-unit follow-up, integrators (BDF and Radau, rtol 1e-10,
  atol 1e-12, max_step 1) and segment-end sampling as v1.
- **Starts:** alternating_plus (8:8) and long_plus (5:11). The minus starts are dropped as exact permutations (open
  choice 2).

## Part D: dose–duration map (free pool)

**Grid:**
- s ∈ {0, 0.25, 0.5, 0.6, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95} (ERK activation × s, applied to all cells).
- d ∈ {0.25, 0.5, 1, 2, 5, 10, 20, 50, 100, 200, 600}.
- s = 1 is the sham: no challenge, so it never converts.
- Sham to t = 1300, as before, for denominators and replication.
- Paths: 2 starts × (1 sham + 10 × 11) × 2 solvers = **444**.

**Refinement, with rules fixed in advance (BDF, then Radau at each final bracket end):**
1. **Duration bisection.** For each (start, s) whose grid has a largest d with p = 0 below a smallest d with p = 1:
   - take geometric midpoints √(lo·hi) until hi/lo ≤ 1.02, or 8 steps;
   - at most 160 BDF paths plus 40 Radau.
2. **Critical dose s_crit** from p at d = 600:
   - lo_s = the largest grid s with p(600) = 1; hi_s = the smallest larger s with p(600) = 0 (s = 1 counts as 0);
   - bisect s at d = 600 until the width is ≤ 0.002, or 8 steps;
   - at most 16 BDF paths plus 4 Radau.
3. **Near-critical points.** At s = lo_s − δ for δ ∈ {0.003, 0.01, 0.03, 0.1} (skipping s < 0):
   - run the d grid, then the duration bisection of rule 1;
   - at most 152 BDF paths plus 16 Radau.

**Fold continuation (no time integration):**
- **System:** the reduced two-group steady-state system. It has a G-high group of n_G identical cells, an N-high
  group of n_N identical cells, and the pool, with
  dF/dt = (n_G·prod(x_G) + n_N·prod(x_N))/16 − kdf·F.
- **Start:** the BDF sham group means at t = 600, s = 1.
- **Continuation:** downward in s with step 0.005, halved on rejection.
  - Accept rule, as in receptor-split-plasticity-corrected: Newton residual ≤ 1e-10, normalised Δz ≤ 0.05, and an
    unchanged sign of det J.
  - On a sign change, bisect s to 1e-5. That point is s_f.
- **At every accepted point,** record:
  - the largest real eigenvalue of the reduced Jacobian;
  - the largest real eigenvalue of the full 65-variable Jacobian at the expanded symmetric state. This flags any
    within-group symmetry breaking before the fold.

## Part C: ligand clamp (complete inhibition only)

**The clamp:** dF/dt = 0 during clamped segments, and the cells then decouple.

**Configurations:**
- **C-own:** each start's pool is frozen at its own t = 600 value, from challenge onset to follow-up end. This
  removes only the dynamic pool response.
- **C-map:** alternating_plus is clamped from t = 0 at F_c ∈ {0.055, F88, 0.075, 0.080, 0.085, F511, 0.100, 0.110}.
  The cells relax 600 under the clamp, then the challenge and follow-up follow.
- **C-swap:** long_plus is clamped from t = 0 at F88 and F511. Together with C-map, this swaps the compositions'
  pools.

**Grid and paths:**
- d ∈ {0.25, 0.5, 0.75, 1, 1.25, 1.5, 2, 3, 5}, plus a clamped sham for every clamped-from-0 configuration;
  C-own uses the free sham.
- Arithmetic bisection to width ≤ 0.01 or 8 steps (as in v1), BDF, with Radau at the final ends.
- Paths: own 36, map 144 + 16 shams, swap 36 + 4 shams, bisection ≤ 96, Radau ends ≤ 24, for **about 356**.

If the G-high state does not survive relaxation at some F_c, that level's denominator is 0 and it is reported as "no
G-high state at this level". This is not a failure.

## Readouts

Per path:
- c and p, with the same denominators as v1, taken from the matching sham;
- end-box counts, including cells in **neither** box at follow-up end (reported as unresolved);
- box constancy over the last 100 units;
- F at challenge onset, at challenge end, and its maximum during follow-up.

For d = 600 holds, the hold end is classed as **stationary** if max normalised |rhs| ≤ 1e-8. A path with p(600) = 0
and a stationary G-high state is "persistent G-high"; with p(600) = 0 and no stationary state it is "unresolved".

Lesson carried over from v1: box entry lags commitment. So conversion is read at follow-up end (p), not at challenge
end (c), and "too short" means c = 0 and p = 0.

## Interpretation, fixed before outcomes

**Part D**
- **D1, critical dose inside the grid:** in both starts hi_s ≤ 0.95, and the d = 600 path at hi_s is persistent
  G-high. Otherwise, conversion happens at every inhibition of 5% or more.
- **D2, monotone dose–duration:** d*(s) is non-decreasing in s wherever finite, in both starts.
- **D3, composition ordering persists:** the 8:8 d*(s) bracket lies wholly below the 5:11 bracket at every s where
  both are finite. Separately report the s_crit order.
- **D4, fold correspondence**, per start, using the s_crit bracket midpoint and s_f:
  - |s_crit − s_f| ≤ 0.005: **ghost-limited**;
  - s_crit > s_f + 0.005: **separatrix-limited** (conversion survives above the fold);
  - s_crit < s_f − 0.005: contradicts the expectation. Flag it as a code or definition problem, not a finding.
  - No fold for s in [0, 1] but a finite s_crit also counts as separatrix-limited.
- **D5, ghost scaling:** fit log d* (geometric bracket midpoints) against log(s_crit,mid − s) over the near-critical
  points. A slope in [−0.65, −0.35] is consistent with saddle-node passage.

**Part C**
- **C1, level dependence:** C-map d*(F) is non-decreasing in F over levels where a G-high state exists.
- **C2, static-level account of composition:**
  - the C-map brackets at F88 and F511 do not overlap;
  - they are in the same order as the free s = 0 brackets;
  - the difference between their midpoints is ≥ 0.8 × the free difference.
- **C3, start independence under clamp:** C-swap brackets overlap the C-map brackets at the same F (both levels).
  This is a check that decoupling and relaxation behave as expected.
- **C4, dynamic pool feedback:** the C-own bracket and the free s = 0 bracket do not overlap for at least one start.
  Report the direction.

## Gates (each part qualifies separately; open choice 1)

- BDF/Radau normalised path ≤ 1e-6, and 0 box disagreements, over all pairs.
- Ligand budget ≤ 1e-9 on unclamped segments; clamped F constant to ≤ 1e-12 relative; physical slack ≤ 1e-9.
- Every challenge end sampled; continuation residual ≤ 1e-10.
- **Replication (Part D):** these paths must match exposure-threshold-v1 with identical sample times and ≤ 1e-8
  normalised state: for both plus starts and both solvers, the sham, s = 0 at d ∈ {0.25, 0.5, 1, 2, 5}, and s = 0.25
  and 0.5 at d ∈ {5, 20, 100}. That is 48 paths.
- **Consistency (Part D):** the s = 0 refined brackets overlap v1's brackets.
- **Success:** all grid and refinement paths complete with no failures.

## Draft forecast (to be fixed at registration)

| Item | p |
|---|---:|
| replication gate passes | 0.95 |
| D1: critical dose inside the grid in both starts | 0.75 |
| D2: d*(s) monotone in both starts | 0.85 |
| D3: 8:8 below 5:11 at every s where both are finite | 0.75 |
| s_crit(8:8) > s_crit(5:11), non-overlapping brackets | 0.65 |
| D4: ghost-limited in both starts | 0.45 |
| D5: scaling slope in [−0.65, −0.35] in both starts | 0.35 |
| all-or-none in every path | 0.90 |
| C1: C-map d*(F) monotone | 0.80 |
| C2: static level accounts for the composition effect | 0.60 |
| C3: swap brackets overlap map brackets at both levels | 0.90 |
| C4: dynamic feedback changes d* for some start | 0.35 |
| all numerical gates pass, both parts | 0.80 |

Reasoning behind the riskier items:
- **D4/D5:** the shallow G-high basin seen in v1 suggests the state is near a fold. But the shallow basin was seen
  under the uninhibited system, which is the separatrix-limited picture.
- **C4:** the pool's 12-unit time scale against sub-unit pulses argues for a small dynamic effect.

## Pre-registration disclosures (draft)

- All v1 outcomes are known, including the post hoc observations: delayed commitment, the challenge-end G values on
  either side of each threshold, and recovery to G ≈ 1.98–2.09.
- While drafting, I read the v1 sham pools at t = 0 and t = 600 and the per-path solver times. I also checked that the
  plus and minus parent states are permutations. No other v1 readout was inspected beyond the assessment.
- No new integration or continuation has been run.

## Runner plan (not written)

- A wrapper over `benchmarks/stage_response/exposure_threshold.py`, reusing its install, segment-end sampling,
  `run_task` structure and assessment helpers.
- Additions:
  - an `s` field in the challenge;
  - a `clamp` option (start time, level) that patches the pool row of the rhs and Jacobian, with its own budget
    accounting;
  - the three refinement loops of Part D and the bisection of Part C;
  - the reduced two-group continuation.
- Tests:
  - the clamp keeps F constant and decouples cells (one cell's trajectory is unchanged when another's state changes);
  - the geometric and s-bisection rules on synthetic inputs;
  - continuation on a known fold, e.g. the uniform map from receptor-split-plasticity-corrected;
  - replication of the 48 v1 paths.
- Smoke run: short clocks and a reduced grid, printing gate values only (lesson from v1's smoke leak).

## Resources

- **Estimate:** about 1,190 paths. With BDF at about 3 s, Radau at about 8 s, and d = 600 holds roughly ×1.5, that is
  about 60 min on 2 workers.
- 2 workers, nice 19, single-threaded BLAS, 6 GiB per worker, external hard wall 3 h, no GPU.
- New output directory `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/dose-duration-clamp-v1`.

## Limits

- One arm; noise-free, no space, division or stage. All-or-none conversion is structural.
- Uncalibrated time. The ERK scale s is a modelling choice, not a measured drug dose-response.
- The fold is computed on the exchangeable two-group reduction. The full-Jacobian check only flags symmetry breaking;
  it does not follow it.
- The clamp is a numerical intervention with no direct experimental counterpart. The nearest are exogenous FGF4 with
  Fgf4-null cells, or a fixed medium FGF level.

## Open choices before registration

1. One study with per-part qualification (default), or Part D and Part C registered separately?
2. Drop the minus starts as exact permutations (default), or keep them, roughly doubling the cost?
3. Radau on every grid path (default), or only at bracket ends plus a fixed subset (d ∈ {1, 5, 100, 600}), which
   roughly halves the runtime?
4. Include the near-critical scaling points (D5, about 170 paths)? Without them, D4 still runs but D5 is dropped.
