# DRAFT protocol: corrected per-cell fold rule and noisy minimum exposure (heterogeneity-noise-corrected-v1)

Claude session, 21 November 2026.

> **Superseded by registration, 21 November 2026:** `docs/heterogeneity_noise_corrected_protocol.json`, with runner `benchmarks/stage_response/heterogeneity_noise_corrected.py`. It was registered as drafted, with H2r kept. Three changes were made before registration, none after any outcome:
> - **Race predictor made precise.** Cells are processed in order of exit time, and a cell predicted rescued keeps its relaxed production. The draft text switched every exiting cell.
> - **Path count** is 1,204. Radau shams were missing from the draft's count.
> - **Cost estimate** is about 3.3 h. The noise-free branches cost more than the draft assumed.
>
> The forecasts are unchanged.

**Status: DRAFT, not registered, nothing run.** Registering it and running it need separate go-aheads.

## Why this study exists

heterogeneity-noise-plasticity-v1 (`docs/heterogeneity_noise_plasticity_assessment.md`) qualified on every numerical gate, but two of its interpretation rules were mis-specified by me:

- **H1** tested the per-cell fold rule using the pool level **at challenge end**. Conversions add producers and raise F up to 2×, and a converted cell stays N-high once u returns above u_f. The rule was therefore checked against the wrong reference point.
- **N5** compared d(p = 0.5), linearly interpolated over a coarse grid (0.5, 0.75, 1), with the midpoint of a fine deterministic bracket. Those two numbers are not comparable.

The v1 verdicts stand: H1 and N5 are false and are not rescored. This study writes the corrected rules down before any new outcome exists and tests them on **fresh** draws and fresh noise. It does not re-analyse the v1 outputs.

The corrected rules were written after seeing v1. The forecasts below are informed by v1, so this is not a blind test.

## A structural fact found while drafting (affects what counts as evidence)

The single-cell circuit is a **monotone system**. I sampled finite-difference Jacobians at 3,000 random states (G ∈ [0,3], N ∈ [0,5], R ∈ [0,5], E ∈ [0,1], e ∈ [0,1]). The off-diagonal signs were the same at every state:

| Effect on ← of | G | N | R | E |
|---|:-:|:-:|:-:|:-:|
| G | | − | 0 | + |
| N | − | | 0 | − |
| R | + | − | | 0 |
| E | 0 | 0 | + | |

In addition, ∂/∂e acts only on E, with sign +.

Group the variables as {G, R, E} versus {N}. Every edge within a group is +, and every edge between the groups is −. So the system is cooperative in the order "G, R, E up and N down", and increasing in its input u.

All cells in a population share F(t), start from the same parent state, and have u_i(t) = g_i·s·F(t)/(F(t)+Kd). Their u values are therefore ordered by gain at all times. By Kamke's comparison theorem, their trajectories are ordered by gain at all times. The G-high box (G ≥ 1.8 and N ≤ 0.2) is an up-set in that order.

What this forces:

1. **v1 H4 (64/64, lowest-gain cells convert first) was forced, not evidence.** A note is added to the v1 assessment.
2. **The necessary direction of the fold rule is forced** whenever F(t) never falls below F_relaxed during the challenge. In v1, the minimum ratio of F to F_relaxed was 1.000. In that case u_i(t) ≥ u_i⁰ throughout. A cell that starts on the G-high branch at u_i⁰ > u_f stays at or above that equilibrium in the order, and so stays in the box.
3. **The rescue order within a population is forced as well:** rescued cells are always the highest-gain ones among the cells predicted to convert.

The sign pattern is checked on sampled states, not proven for every state. The registered runner will repeat the check, on 10,000 states plus the visited states of every Part H path, as a gate (below).

Items that only restate these facts are labelled **consistency** in the forecast. They are not counted as findings.

## Shared setup (unchanged from v1 unless stated)

- **Model:** arm g1_n3_L (Kag2 0.55, vsn2 3, Kaf 10.388), 16-cell shared pool.
- **Pool:** dF/dt = mean(vsf·hill(N; Kaf, 4)) − kdf·F, with kdf = 0.0825 and Kd = 2. No receptor uptake.
- **Starts:** alternating_plus (8:8) and long_plus (5:11).
- **Boxes:** G-high is G ≥ 1.8 and N ≤ 0.2. N-high is N ≥ 1.6 and G ≤ 0.2.
- **Single-cell fold:** u_f = 0.027714, recomputed by continuation as a gate.
- **Deterministic references** (dose-duration-requalify-v1, qualified):
  - d* bracket at s = 0: [0.56939, 0.57559] for 8:8 and [0.88769, 0.89735] for 5:11.
  - s_crit: [0.846875, 0.848438] for 8:8 and [0.623438, 0.625] for 5:11.
- **Fresh randomness:**
  - Gains use seed `[20261122, draw]`. v1 used `[20261121, draw]`.
  - Noise uses PCG64 `[20261122, start index]`.
  - Common random numbers across ω and across branches, as in v1.
- **Tolerances:** rtol 1e-12, atol 1e-14, max_step 1.
- **Runner:** a new module that wraps v1's module H. v1's runner and the files it pins are not edited.

## Part H: gain heterogeneity, sustained holds only

**Design:**
- CV in {0.05, 0.10, 0.20}, with 16 fresh lognormal draws each (mean 1).
- Both starts.
- Relaxation of 600 at s = 1, a hold at s for 600, then a follow-up of 600 at s = 1.
- **s grid {0.5, 0.55, 0.6, 0.65, 0.7, 0.8, 0.85, 0.9, 0.95}** for both starts. The added points 0.55, 0.6 and 0.65 fill v1's gap around the 5:11 fold.
- Radau checks on 4 draws. Shams on every draw. 4 zero-heterogeneity paths compared against requalify-v1.
- v1's complete-inhibition paths are dropped, because they only served H4, which was forced.

**Path count:** 864 BDF holds, 216 Radau, 96 shams and 4 zero-heterogeneity paths, 1,180 in total.

**Denominators** as in v1: cells that are G-high at start and G-high at relaxation end.

### Reference point

The reference is **u_i⁰ = g_i·s·F_relaxed/(F_relaxed + Kd)**, the pool level at the end of relaxation, before the challenge. The readout is the challenge-end box.

Scored cells are denominator cells with |ln(u_i⁰/u_f)| ≥ 0.005.

- The **rescue zone** is the set of scored cells with u_i⁰ ≤ u_f.
- A zone cell is **rescued** if it is G-high at challenge end, and **converted** otherwise.

### Race predictor (computed by the runner from single-cell quantities, before any comparison)

For each hold path:

1. For each zone cell, take T_i as the first time a **lone** cell leaves the G-high box. The lone cell starts from that cell's relaxed state and is held at constant u = u_i⁰. It is integrated with the same solver and tolerances, up to 600; if it never leaves, T_i = ∞. Cells outside the zone get T_i = ∞.
2. Production is a step switch. Each cell produces q_i = vsf·hill(N_i) at its relaxed N until T_i. After T_i it produces q_Nhigh, the mean q of that population's start-N-high cells at relaxation end.
3. F̂(t) is integrated from dF̂/dt = mean_i q_i(t) − kdf·F̂, with F̂(0) = F_relaxed. It is piecewise exact between switch times.
4. A zone cell is **predicted rescued** if g_i·s·F̂(T_i)/(F̂(T_i) + Kd) > u_f. In words: by the time the cell would have left the box, earlier converts have raised F enough to put it back above the fold.

Known biases of the predictor, stated in advance:
- The lone cell does not feel the rising F, so T_i is too short and the predictor under-predicts rescue.
- The step switch ignores how gradually production changes.

Nothing in the predictor uses the coupled path's outcome.

### Items

| Item | Rule | Kind |
|---|---|---|
| **H1c** (corrected H1) | Over all CV > 0 BDF holds: (a) no scored cell with u_i⁰ > u_f leaves G-high by challenge end; **and** (b) every rescued zone cell has challenge-end u_i > u_f. The rule also reports min over paths of F(t)/F_relaxed during the challenge. | consistency (forced by monotonicity and the end steady state, given F(t) ≥ F_relaxed) |
| **H1a** | Accuracy of "G-high iff u_i⁰ > u_f" over scored cells is ≥ 0.98. This is v1's threshold applied at the corrected reference point. | informative (v1 post hoc gave 0.970) |
| **H1r** | Over zone cells, the race predictor's balanced accuracy (the mean of recall on rescued and recall on converted) is ≥ 0.80. False if either class is empty. | informative |
| **H2r** | Replication of H2 on the fixed grid: at CV 0.10, the pooled p of sustained holds takes at least two values strictly between 0 and 1 over the s grid, in both starts. | informative, though the grid was designed knowing v1 |

The following are reported without being scored:
- the rescue count by CV, start and s;
- H1r's confusion matrix and its recall in each class;
- the forced rescue order (a check that it is 100%);
- the pooled p table.

## Part N: noisy minimum exposure on a fine grid

**Design:**
- Chemical Langevin noise exactly as in v1: Euler–Maruyama with a fine step of 0.0025 and a coarse step of 0.005 from paired increments, clipping counted.
- ω in {1000, 300, 100}, with 64 fresh populations per (start, ω).
- Relaxation of 600 at s = 1, then branches from the relaxed state over 700 units: the challenge, then a follow-up of 600.

**Branches (22 per start):**
- sham;
- complete inhibition (s = 0) for d on a **fine per-start grid** with step 0.05:
  - 8:8: d ∈ {0.30, 0.35, …, 1.20} (19 values);
  - 5:11: d ∈ {0.55, 0.60, …, 1.45} (19 values);
- d ∈ {2, 5} for continuity with v1.

v1's partial-hold branches (N2) are dropped.

**Noise-free branch (ω = ∞):** the same Euler integrator at 0.0025 with the noise term off, 1 population per start, on the same d grid. It gives the like-for-like deterministic curve.

**Readouts:**
- Pooled p as in v1: window-averaged boxes, with denominators taken from the relaxation window.
- **d50(ω)** is the linear interpolation of pooled p = 0.5 over the fine grid.
- Its **95% CI** comes from a population bootstrap: seed 7, 1,000 resamples. Each resample redraws populations, recomputes the pooled curve and interpolates.
- If more than 25 of the 1,000 resamples cannot be interpolated, the CI is undefined.

**Per-start classification at each ω:**
- **shorter:** the CI upper end is below the requalify bracket's lower end;
- **longer:** the CI lower end is above the bracket's upper end;
- **indistinguishable:** otherwise, or if the CI is undefined.

### Items

| Item | Rule | Kind |
|---|---|---|
| **N5c** (corrected N5) | At ω 300, both starts are classified **shorter**. | informative |
| **N5L** | At ω 300, 5:11 is classified **longer**. | informative |
| **N5m** | In each start, d50 is monotone in ω across (1000, 300, 100), in either direction, and defined at all three. | informative |

Reported without being scored:
- d50 and CI for every (start, ω);
- d50 from the ω = ∞ curve on the same grid, the like-for-like comparison that v1 did post hoc;
- widths d(0.9) − d(0.1), replicating v1's N4;
- the sham p.

## Numerical gates (qualify per part)

**Part H:**
- BDF/Radau normalised path ≤ 1e-6, with 0 box disagreements.
- Ligand budget ≤ 1e-9 and physical slack ≤ 1e-9.
- Every challenge end sampled.
- Fold continuation residual ≤ 1e-10 and |u_f − 0.027714| ≤ 1e-5.
- Zero-heterogeneity paths match requalify-v1 to ≤ 1e-8.
- The race predictor's lone-cell integrations complete. As a check, a lone cell at u⁰ > u_f never leaves the box.
- **Monotone sign pattern** at 10,000 random states and at every saved state of every BDF hold path:
  - off-diagonal entries with |J| > 1e-10 never take the opposite sign to the table above;
  - ∂/∂e is non-negative on E and below 1e-12 elsewhere.
  If this gate fails, H1c and the forced-order statements are reported as not established.

**Part N:**
- Noise-off Euler reproduces the requalify BDF sham at t = 600 to ≤ 1e-3, normalised.
- No clip from a value ≥ 0.01, and no E clip.
- Fine/coarse pooled p gap ≤ 0.05 for every (start, ω, branch).
- Fine/coarse end-box agreement ≥ 99%.
- **New:** the ω = ∞ curve steps from 0 to 1 between the two grid points that contain the requalify bracket. Those are 0.55 and 0.60 for 8:8, and 0.85 and 0.90 for 5:11.

**Both parts:** all paths and jobs complete, with no failures.

## Provisional forecast (to be fixed at registration)

| Item | p | Basis |
|---|---:|---|
| H1c | 0.97 | forced if F(t) ≥ F_relaxed and the sign pattern holds |
| H1a | 0.25 | v1 post hoc gave 0.970; the added near-fold s points add more rescue-zone cells |
| H1r | 0.50 | crude predictor, biased towards too little rescue |
| H2r | 0.85 | the 5:11 points at 0.6 and 0.65 straddle the fold at CV 0.10 |
| N5c | 0.10 | a logistic fit through v1's coarse ω 300 points gives about 0.581 for 8:8 (inside or just above the bracket) and 0.910 for 5:11 (above it) |
| N5L | 0.50 | 0.910 against a bracket upper end of 0.897, with a CI from 64 populations |
| N5m | 0.55 | v1's coarse 8:8 values were not monotone in their mid-curve p |
| Part H gates | 0.90 | the monotone-sign gate is new |
| Part N gates | 0.85 | more branches near threshold, where fine/coarse p is most sensitive |

## Cost

Part H: about 1,180 paths × 6.8 s ≈ 8,000 s of CPU.

Part N: 6 jobs of about 2,100 s each ≈ 12,600 s. The noise-free branches are negligible.

At 2 workers, `nice -n 19`, single-threaded BLAS and no GPU, that is **about 2.9 h**. Launch with `timeout 21600`.

Output: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/heterogeneity-noise-corrected-v1`.

## Disclosures

- The corrected rules, the race predictor, the added s points and the fine d grid were all designed after seeing v1's outcomes and its post hoc analysis.
- The monotonicity finding was made while drafting this protocol. It downgrades v1's H4, and this study's H1c, to consistency checks.
- Smoke runs before registration will print gate values only.
- Gates can change only before registration, and any change will be disclosed.

## Limits

- 16 cells, a shared pool, no space and no receptor uptake.
- Heterogeneity is in ERK gain only.
- The race predictor is deliberately crude. If it fails H1r, that is a statement about this predictor, not about whether pool feedback can be predicted at all.
- Nothing here touches the held-out Saiz data, the reserved NG-1/3 arrays or the quarantined NG-6.
