# Graded plasticity from cell heterogeneity and expression noise: DRAFT protocol

> **Superseded by registration, 21 November 2026:** `docs/heterogeneity_noise_plasticity_protocol.json`, with runner
> `benchmarks/stage_response/heterogeneity_noise_plasticity.py`. The open choices were taken at their defaults.
> **One gate changed before registration:** the Part N clipping gate below ("≤ 1e-6 of all updates") failed in the
> smoke run for a structural reason. Clipping is G near zero in N-high cells, the chemical-Langevin zero boundary.
> It was replaced by "no clip from a value ≥ 0.01, and no E clip"; the protocol gives the diagnosis. The forecasts
> are unchanged.

Claude session, 21 November 2026. Draft, not registered, nothing run. Proposed version name
`heterogeneity-noise-plasticity-v1`. This follows `dose-duration-requalify-v1`
(`docs/dose_duration_requalify_assessment.md`), follow-up 1.

## Why this study

The qualified runs so far (exposure-threshold-v1, dose-duration-clamp-v1 Part C, dose-duration-requalify-v1) show
that, in the g1_n3_L arm, one cell-level fold controls G-high plasticity:
- the minimum exposure and the critical inhibition level are both set by how far ERK input must fall to reach that
  fold;
- the cell mix matters only through the resting pool level.

**The limitation:** every cell is identical and noise-free, so conversion within a population is all-or-none by
construction. Embryos convert ICM cells in a graded way. This study adds the two simplest sources of cell-to-cell
difference, separately:
- **Part H, static heterogeneity:** each cell has its own fixed ERK-activation gain.
- **Part N, intrinsic noise:** chemical-Langevin expression noise on G, N and R, with all cells identical.

## A fact found while drafting that sharpens the predictions

The cell reads the pool only through ERK activation, which is proportional to e·F/(F+Kd): e is the ERK scale (the
inhibition level), F the pool, Kd = 2. So a single cell's dynamics depend on e and F only through
**u = e·F/(F+Kd)**, and its G-high fold is a single number u_f.

Checked against the qualified folds:

| Start | s_f | F at fold | u_f |
|---|---:|---:|---:|
| 8:8 | 0.847218 | 0.067637 | 0.027714 |
| 5:11 | 0.623721 | 0.093000 | 0.027714 |

They agree to six digits. The composition effect is therefore exactly "different F, same u_f".

**Per-cell rule.** With a per-cell gain g_i multiplying ERK activation, cell i has u_i = g_i·s·F/(F+Kd). At steady
state it can be G-high only if **u_i > u_f**. This gives a parameter-free, per-cell prediction of which cells convert
under a sustained hold, given the pool. The noise-free picture also predicts which cells convert first under complete
inhibition: those with the least ERK input.

## Shared elements

- **Model:** the g1_n3_L arm (Kag2 = 0.55, vsn2 = 3, Kaf = 10.388), the published receptor law, and the 16-cell
  shared pool.
- **Starting states:** the parent states (alternating_plus 8:8, long_plus 5:11), relaxation 600 under the study's
  heterogeneity or noise, challenge from t = 600, follow-up 600.
- **Boxes:** G-high G ≥ 1.80 and N ≤ 0.20; N-high N ≥ 1.60 and G ≤ 0.20.
- **Denominators** (per population): cells G-high at relaxation end on the matching sham.
- **Conversion:** p = the fraction of those cells N-high at follow-up end; c = the same at challenge end.

## Part H: static ERK-gain heterogeneity (deterministic)

**Gains:**
- g_i = exp(σ z_i − σ²/2) with z_i standard normal (mean 1).
- CV ∈ {0.05, 0.10, 0.20}, with σ = √ln(1 + CV²).
- **16 draws** of z (16 cells each) from a fixed seed. The same z are used at every CV and in both starts (a paired
  design), so a cell's gain rank is the same throughout.

**Implementation:** a per-cell ERK scale e_i = g_i·s. This is the same mechanism as inhibition, so the u-rule applies
directly. It needs a pool model with a separate cell object per cell; the current `MeanLigandCircuit` shares one.

**Challenges** (per start, CV and draw):
- sham;
- **sustained holds** at s ∈ {0.5, 0.7, 0.8, 0.85, 0.9, 0.95} for d = 600;
- **complete inhibition** at d ∈ {0.25, 0.5, 0.75, 1, 1.5, 2}.

**Paths:** 2 starts × 3 CV × 16 draws × 13 challenges = 1,248 BDF. Radau runs for draws 0–3 at every CV, start and
challenge (312), for the solver gate.

**Integrators:** BDF and Radau at **rtol 1e-12, atol 1e-14** (the requalification tolerances), max_step 1, sampled
every 5 plus segment ends.

**Single-cell continuation:** u_f is computed in-run by fold-aware continuation of the single-cell G-high state in u,
with no pool (algebraic). It is expected to reproduce 0.027714.

**Readouts:**
- per cell: g_i, u_i at relaxation end and at hold end (using that time's F), and box at start, relaxation end,
  challenge end and follow-up end;
- per population: denominators, c, p and pool;
- **predicted converters at the pre-challenge pool:** cells with g_i·s·F_relaxed/(F_relaxed + Kd) ≤ u_f.

## Part N: intrinsic expression noise (stochastic)

**Noise law,** as in noise-formation-v1:
- dX = (p − d) dt + √((p + d)/ω) dW for X ∈ {G, N, R}, with production p and first-order loss d;
- ERK and the shared pool deterministic; negative values set to zero and counted.
- Drift terms rebuilt for the arm: arm parameters, the published receptor law, the ERK scale on activation, and the
  rescaled Kaf. A test must show the drift equals `ReceptorVariantCircuit.rhs` to roundoff.

**Noise levels:** ω ∈ {1000, 300, 100} (the range used in earlier noise studies). All cells identical.

**Populations:** 64 per (start, ω), each 16 cells, with seeded increments.

**Common random numbers:** relax once per (start, ω), then branch every challenge from the same relaxed state with
the same subsequent increments. Comparisons between challenges are then paired.

**Challenges:**
- sham;
- **complete inhibition** at d ∈ {0.25, 0.5, 0.75, 1, 1.5, 2, 5};
- **sustained partial holds** for d = 100 at s = s_f − 0.05 and s_f + 0.05 for each start: s ∈ {0.80, 0.90} for 8:8
  and {0.57, 0.67} for 5:11.

**Integrator:** Euler–Maruyama, fine step 0.0025 paired with coarse step 0.005 on the same Brownian path (summed
increments), as before.

**Readouts:**
- window-averaged G and N over the 10 units before each readout time (relaxation end, challenge end, follow-up end),
  then boxes;
- per-cell conversion; pooled p with population-bootstrap 95% intervals;
- spontaneous conversion on the sham (G-high at relaxation end → N-high at follow-up end, with no challenge);
- the number of clipped values.

**Cost:** vectorised over populations. About 6 jobs (start × ω), each one relaxation plus 12 branches of about 700
units.

## Interpretation, fixed before outcomes

**Part H**
- **H1, per-cell fold rule:** over all sustained-hold paths, a cell's box at hold end is predicted by the rule
  "G-high iff u_i(hold end) > u_f".
  - Cells within 0.5% of the boundary (|ln(u_i/u_f)| < 0.005) are excluded as ambiguous.
  - The rule holds if accuracy is ≥ 0.98 among cells G-high at relaxation end.
- **H2, graded population response:** at CV 0.10, in both starts, pooled p over the s grid of sustained holds takes at
  least two values strictly between 0 and 1.
- **H3, pool feedback limits conversion:** in at least one population and hold, fewer cells convert than the rule
  predicts at the pre-challenge pool. Converting cells raise F, which lifts the rest back above u_f. Report how often
  and by how much.
- **H4, conversion order under complete inhibition:** among (population, d) cases with partial conversion (some but
  not all denominator cells converted), the converters are exactly the k lowest-gain denominator cells in ≥ 95% of
  cases.
- **H5, heterogeneity erodes the starting identity:** at CV 0.20, at least one population loses a start-G-high cell
  during relaxation at s = 1. The rule predicts this for cells with g_i < u_f(F + Kd)/F, about 0.85 at the 8:8 pool.

**Part N**
- **N1, spontaneous switching:** sham conversion is non-decreasing as ω falls, and is 0 at ω = 1000 in both starts.
- **N2, soft critical dose:** at s = s_f + 0.05 (above the fold) and ω = 100, pooled p > 0 in at least one start.
  Noise converts cells the deterministic model never converts.
- **N3, graded minimum exposure:** at ω = 300, in both starts, pooled p under complete inhibition takes at least one
  value strictly between 0 and 1 over the d grid.
- **N4, sharper transition with less noise:** the d width between pooled p = 0.1 and 0.9 (linear interpolation on the
  d grid) is non-increasing in ω, in both starts. Widths that cannot be interpolated are reported as bounds and the
  item is scored false.
- **N5, noise shortens the minimum exposure:** at ω = 300, the interpolated d at pooled p = 0.5 is below the
  deterministic d* bracket midpoint (0.573 for 8:8, 0.892 for 5:11), in both starts.

## Gates

**Part H:**
- BDF/Radau normalised path ≤ 1e-6, and 0 box disagreements, over the Radau subset;
- budget ≤ 1e-9; slack ≤ 1e-9; challenge ends sampled; continuation residual ≤ 1e-10;
- |u_f − 0.027714| ≤ 1e-5;
- **zero-heterogeneity check:** with all g_i = 1, the sham and the s = 0, d = 1 path reproduce
  dose-duration-requalify-v1 to ≤ 1e-8 with identical times.

**Part N:**
- **Step-size convergence:** for every (start, ω, challenge), fine and coarse pooled p differ by ≤ 0.05, and box
  labels agree for ≥ 99% of cells.
- **Clipping:** clipped values ≤ 1e-6 of all updates.
- **ω → ∞ check:** with the noise term off, the EM drift reproduces the deterministic BDF sham state at t = 600 to
  ≤ 1e-3 normalised, for both starts.

**Each part qualifies separately.**

## Draft forecast (to be fixed at registration)

| Item | p |
|---|---:|
| H1: per-cell fold rule accuracy ≥ 0.98 | 0.80 |
| H2: graded response at CV 0.10, both starts | 0.85 |
| H3: pool feedback limits conversion somewhere | 0.75 |
| H4: lowest-gain-first in ≥ 95% of partial cases | 0.70 |
| H5: identity erosion at CV 0.20 | 0.80 |
| N1: spontaneous switching rises as ω falls, 0 at ω 1000 | 0.55 |
| N2: noise converts above the fold at ω 100 | 0.70 |
| N3: graded minimum exposure at ω 300 | 0.75 |
| N4: transition width non-increasing in ω | 0.55 |
| N5: noise shortens the minimum exposure at ω 300 | 0.65 |
| Part H gates pass | 0.85 |
| Part N gates pass | 0.75 |

**Reasoning behind the riskier items:**
- **H1** could fail if a cell above u_f stays out of the G-high basin (for example, already committed during the
  hold), or if some cells end in neither box.
- **N1:** a rough linear-noise estimate gives a G standard deviation of about 0.14 at ω = 100 and 0.045 at ω = 1000.
  The uninhibited separatrix is about 0.3 below the G-high state (G about 1.98 to 1.68 for 8:8). So spontaneous
  switching is likely at ω = 100, and may not be exactly zero at ω = 1000 over 1,200 units.
- **N4:** width estimates from a coarse d grid and 64 populations are noisy.

## Pre-registration disclosures (draft)

- All earlier outcomes are known.
- While drafting, I computed u_f from the dose-duration-requalify-v1 continuation endpoints (s_f, F at fold, and
  Kd = 2 from the arm parameters).
- I read the noise-formation-v1 code and protocol, and the ω and step choices of earlier noise protocols.
- No new integration has been run.

## Runner plan (not written)

**Part H:**
- A `HeterogeneousPool` model: per-cell `ReceptorVariantCircuit` objects with ERK scale g_i·s, the same pool equation
  and an analytic Jacobian.
- A runner reusing the dose-duration-clamp task, sampling and readout code.
- A single-cell continuation in u, reusing `follow`.

**Part N:**
- A vectorised EM integrator, adapted from `embryo/noise_formation.py`, with arm drift terms and common-random-number
  branching.

**Tests:**
- the drift equals `ReceptorVariantCircuit.rhs`;
- `HeterogeneousPool` with all g_i = 1 equals `MeanLigandCircuit`;
- the u-dependence identity: the cell rhs is unchanged under (e, F) → (e′, F′) with equal u;
- the rule and rank evaluations on synthetic inputs;
- paired-step increments;
- refusal without a protocol.

**Smoke run:** short clocks, small grids, gate values only.

## Resources

- **Part H:** about 1,560 ODE paths at rtol 1e-12. BDF is about 4 s and Radau about 18 s per path (from the
  requalification timing), so about 85 min on 2 workers.
- **Part N:** 6 vectorised jobs of 64 populations, about 8,000 units of simulated time each at dt 0.0025, fine plus
  coarse. Extrapolating from noise-formation-v1 (888 s for 96 populations × 18 configurations × 300 units), roughly
  60–80 min on 2 workers.
- 2 workers, nice 19, single-threaded BLAS, 6 GiB per worker, external hard wall 6 h, no GPU.
- New output directory
  `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/heterogeneity-noise-plasticity-v1`.

## Limits

- One arm.
- **Heterogeneity is in ERK gain only.** Other sources, such as GATA6 or NANOG production rates, would give a
  different conversion order.
- ω is not calibrated to molecule numbers. ERK and the pool are deterministic. No space, division or stage.
  Uncalibrated time.
- The two parts are not combined; static and dynamic variability together is a later question.

## Open choices before registration

1. **Both parts in one study** (default, each qualifying separately), or **Part H only** first? Part H is
   deterministic, cheaper, and gives the sharpest test: the per-cell fold rule.
2. **Heterogeneity levels:** CV ∈ {0.05, 0.1, 0.2} (default), or add 0.3?
3. **Noise levels:** ω ∈ {1000, 300, 100} (default), or add 3000 so the low-noise end is closer to deterministic?
4. **Population counts:** 16 draws (Part H) and 64 noise populations (Part N) by default, or double them for tighter
   intervals at about twice the cost?
