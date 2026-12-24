# Stage 6 fresh dividing-zygote (`1 → 32 → 64`-cell) cavitation and three-objective coupling protocol

## 1. Scope, representation boundary, and cohort design

Sections 4 and 6 of the [blastocyst test plan](blastocyst_test_plan.md) require advancing beyond static 64-cell archived endpoints ([moving-lumen ICM assessment](blastocyst_moving_lumen_icm_assessment.md)) to a **feasibility cohort of three new independent fresh-zygote developmental histories (`seeds 1308, 1309, 1310`)** in which:

1. **Emergent outer sealing (`t_seal`):** Outer epithelial tight-junction sealing emerges dynamically from sustained blastomere outer-surface exposure, apical polarization, and rim junction continuity—strictly blind to cell address, cleavage direction, and `NANOG / GATA6` (`N / G`) levels.
2. **Cavitation across `32 → 64` divisions (`t_inflate`):** Pressurized contact microlumens initiate from apposed interfaces across the compacted morula, drain to the bath prior to `t_seal`, compete via three-cell Plateau-border hydraulic conduits once sealed, and inflate an explicit `(N_cells(t) + 1)`-compartment 3D Laguerre blastocoel **during** the asynchronous `32 → 64`-cell division wave (`t ∈ [8.0, 16.0]`) and subsequent maturation (`t ∈ [16.0, 36.0]`), tracking individual pockets by overlap lineage rather than `argmax` volume alone.
3. **Live three-objective `N / G / F` coupling (`t_commit`):** One unbroken, mass-conserving `AmountRegulatoryNetwork` (`embryo/extracellular_amount.py`) evolves from the `1`-cell zygote (`t = 0.0`) through all `63` cleavages to `t = 36.0` with **zero added chemical noise** and **unchanged archived kinetic/transport constants**, testing whether `t_seal < t_inflate < t_commit` holds so cavity expansion occurs while `ICM` progenitors remain plastic, and comparing matched `no_cavity`, `unsealed_tj_ko`, `reduced_inflation`, `hydraulics_only`, `two_way_coupled`, `two_way_shuffled`, and `luminal_fgf_pool` conditions within each history.

**Representation & hardware disclosure:** Production CUDA phase-field kernels lack pressurized fluid compartments and tight-junction hydraulics (and host CUDA execution is currently unavailable under a `580.178.04 / 580.196` NVML kernel/driver mismatch). Tissue geometry is therefore modeled on CPU (`< 450 MB` peak RSS) in the explicitly declared 3D moving-seed Laguerre/power-diagram polyhedral foam (`embryo/power_partition.py`, convex polyhedral cells with exact volume constraints and constrained adjoint interfacial-energy descent). This tests the coupled developmental rules in a closed 3D polyhedral tissue bridge and does not claim free-surface phase-field qualification.

---

## 2. Fresh-zygote `1 → 32 → 64` cleavage and emergent tight-junction sealing

Initialize each history (`seed ∈ {1308, 1309, 1310}`) at `t = 0.0` as one spherical zygote (`address ''`) of conserved total cytoplasmic volume `V_cells = 2.1536308122595003` (`R_0 = (3 V_cells / (4π))^(1/3) = 0.801119`), enclosed by the 42-normal golden-spiral convex envelope (`ENV_NORMALS`), with archived `h1301` regulatory constants (`η = 0.1`, `θ = 0.5`, `α = 10.0`, `K = 0.9`, `τ_g = 0.1`, `τ_f = 0.1`, `length_squared = 0.4531189267839659`, `g_scale = 0.8773605986236046`, total secretion capacity `Q_tot = 0.219150448`, total uptake capacity `U_tot = 0.109575224`, homogeneous steady state `(N_unif, G_unif)` from `RegulatoryNetwork.uniform()`, and `F(0) = 0.9259544808399375`).

### Cleavage schedule and pure Hertwig division law
Evolve six cleavage generations over `t ∈ [0.0, 16.0]`, followed by `20.0` units of 64-cell maturation (`t ∈ [16.0, 36.0]`):
- **Pre-morula & morula (`1 → 2 → 4 → 8 → 16`, `t ∈ [0.0, 6.0]`):** Four generations of `Δt = 1.5` each (`t = 1.5, 3.0, 4.5, 6.0`), cleaving in seed-permuted batches of up to `4` cells followed by `2` constrained Armijo relaxation steps (`Γ_cc^0 = 0.70`, `W_cell = 1.00`).
- **Compacted `16 → 32` morula (`t ∈ [6.0, 8.0]`):** Four asynchronous `4`-cell sub-epochs (`Δt = 0.5` each; `n = 20, 24, 28, 32`).
- **Asynchronous `32 → 64` cavitation/cleavage wave (`t ∈ [8.0, 16.0]`):** Eight asynchronous `4`-cell sub-epochs (`Δt = 1.0` each; `n = 36, 40, 44, 48, 52, 56, 60, 64`), identical across all seven arms within a history.
- **Post-cleavage maturation (`t ∈ [16.0, 36.0]`):** Ten epochs of `Δt = 2.0`, each with `2` constrained Armijo steps (`step_dt = 0.08`) of the cavity foam, and `0.5`-unit chemical sampling throughout `[6.0, 36.0]`.
- **Shared reference schedule:** The `1 → 64` reference cleavage (cell volumes, nuclear capacities, addresses, cleavage axes, `ICM`/`TE` topology, contact graphs and `S_TJ(t)`) is computed **once per history** and is identical across arms. Each cavity arm then carries its own persistent displaced 3D seed coordinates, splitting mother seeds along the reference cleavage axis during `32 → 64` divisions.

When mother `m` divides, compute her exact polyhedral volume centroid `c_m` and second-moment covariance `Σ_m`. Select cleavage axis `u_m` along the largest eigenvector of `Σ_m` (`Hertwig's long-axis rule`, falling back to a seeded isotropic unit vector only when shape axis ratio `< 1.03`). Compute the exact half-polyhedron cut fraction `f_v = clip(V(P_m ∩ {x : (x − c_m)·u_m ≤ 0}) / V_m, 0.485, 0.515)`. Place daughter seeds at `c_m ∓ 0.30 r_m u_m` (clamped inside `0.88 R_env`), assign cytoplasmic volumes `f_v V_m` and `(1 − f_v) V_m`, partition extensive `[V N, V G, E F]` via exact column-stochastic transfer `f_v : (1 − f_v)` (so concentrations `N, G, F` are continuous at birth with zero partition noise), and divide nuclear secretion/uptake capacities `(q_m, u_m)` equally (`0.5 : 0.5`) between the two diploid daughter nuclei. Define `ICM` cells topologically at every epoch by exclusion from the outer envelope (`A_{i,wall} == 0`) and `TE` cells by `A_{i,wall} > 0`.

### Emergent apical polarity and outer tight-junction continuity (`t_seal`)
From 8-cell compaction onset (`t = 4.5`), each cell `i` evolves scalar apical polarity `p_i(t) ∈ [0, 1]` (`p_i(4.5) = 0`) driven solely by its outer-surface exposure fraction `f_{ext,i} = A_{i,wall} / (A_{i,wall} + ∑_j A_{ij})`:

$$
\frac{dp_i}{dt} = k_{\mathrm{pol}} \frac{f_{\mathrm{ext},i}^2}{f_{\mathrm{ext},i}^2 + f_0^2}(1 - p_i) - k_{\mathrm{depol}}\,\mathbb{I}_{f_{\mathrm{ext},i}=0}\,p_i,
$$

with `k_pol = 0.85`, `f_0 = 0.08`, `k_depol = 0.80` (at division, daughters inherit `p_m` scaled by post-cleavage exposure indicator `1` if `A_{d,wall} > 0` else `0.5` before decaying). Across all rim-exposed outer contacts `R_ext(t) = {(i, j) : A_ij > 10⁻⁵, A_{i,wall} > 0, A_{j,wall} > 0}`, define weak-link epithelial ring continuity

$$
S_{\mathrm{TJ}}(t) = \left(\frac{1}{|\mathcal{R}_{\mathrm{ext}}(t)|}\sum_{(i,j)\in\mathcal{R}_{\mathrm{ext}}(t)} \max(p_i p_j, 10^{-6})^{-2}\right)^{-1/2}.
$$

Paracellular bath leak on each outer rim scales as `g_leak(t) = g_{leak,0} [1 − smoothstep((S_TJ(t) − S_seal) / ΔS)]` (`S_seal = 0.65`, `ΔS = 0.08`, `g_{leak,0} = 350` in dimensionless pocket units; `t_seal` is the first time `S_TJ(t) ≥ S_seal`).

---

## 3. Contact-network hydraulics, pocket tracking, and sub-mural 3D inflation

Starting at `t = 6.0` (`16`-cell morula, prior to `t_seal`), every active cell–cell contact `e = (i, j)` (`A_e > 10⁻⁵`) carries a microlumen of dimensionless volume `u_e = V_e / V_ref` (`V_ref = 10⁻⁴ V_cells`), initialized with total `∑u = 2` and the Stage 4a deterministic area seed (radius `∝ 1 + 0.01 s z_e`, `z_e` = normalized contact-area score, cubed and renormalized; `s = +1`, plus reversed `s = −1` runs). Over each inter-division interval, integrate (BDF with analytic Jacobian, `rtol 1e-8`, `atol 1e-10`):

$$
\frac{du_e}{dt} = J\,\Big(1 - \frac{\sum u}{u_{\mathrm{cap}}}\Big)_+\,\big(0.04\,\hat A_e + r_e^2 g_e\big) - \sum_{e'} L_{ee'}\,p_{e'} - \mathbb{I}_{e \in \mathcal{R}_{\mathrm{ext}}}\,g_{\mathrm{leak}}(t)\,(0.5 + r_e^2)\,(p_e)_+ ,
$$

with the unchanged Stage 4a pressure law `p_e = γ_e (u_e − u_min) / (r_e (u_e + u_core))`, `r_e = u_e^{1/3}`, `u_min = 0.01`, `u_core = 0.10`, `γ_0 = 2.0`, pump gate `g_e = (u_e − u_min)² / ((u_e − u_min)² + u_min²)`, and Plateau-border Laplacian `L` with conductance `G_cond = 120` on every pair of contacts sharing a three-cell border. Pump rates are `J = 2.15` (intact, `u_cap` at `f_cav = 0.256`) and `J = 1.18` (`reduced_inflation`, `u_cap` at `f_cav = 0.129`). Initial pockets (`u ≈ 6 × 10⁻³`) inflate past `u_core` before sealing completes, so the network sits on the Young–Laplace branch where larger pockets have lower pressure and coarsen.

> **Conditional labelling (added 2 December 2026, before any cohort output existed).** `G_cond = 120` is an **assumed** conductance chosen so the network coarsens on the developmental time scale; it is not measured. The resolved conductance study (`blastocyst-resolved-conductance-noise-v1`) found that the resolved wide-slit value is about `2.15 × 10⁻⁶` of an assumed network conductance and that no single cavity forms at that value. Every Stage 6 readout that depends on pocket competition — `t_dominant`, rank swaps, cavity position and eccentricity, two-way steering, blastocoel-roof sorting, the luminal pool — is therefore **conditional on the assumed conductance**. Readouts that do not depend on it (cleavage geometry, emergent `t_seal`, total water and `t_inflate`, `ICM` `N/G` commitment in `no_cavity`) are reported separately. An eighth arm, `slit_conductance_null`, tests the dependence directly.

Across each `4`-cell cleavage step `m → (d_1, d_2)`, remap every mother pocket across `(d_1, k)` and `(d_2, k)` proportionally to realized post-cleavage contact areas (falling back to `(d_1, d_2)` if detached), conserving water to `< 10⁻¹²`, and propagate persistent `track_id` labels by mutual `> 50%` water-mass continuation or unique `≥ 30%`-overlap / `≥ 10%`-IoU matching (recording `n_pockets` above `10⁻³ V_cells`, `largest_share`, `t_inflate` at `f_cav ≥ 0.02`, `t_dominant` at `≥ 80%` share for `3` consecutive observations, and rank-swap count).

Once `f_cav(t) ≥ 0.015`, couple the fluid volume `f_cav(t)` into explicit 3D compartment `n_cells(t)` of the Laguerre foam (`outer envelope scaled by (1 − f_cav)^(-1/3)` around `x_0`). Initialize the 3D lumen seed along the water-weighted pocket centroid direction from `x_0`, bounded inside `0.60 R_env(t)` (`W_cav = 2.60`, radial seed guard `||s_lum − x_0|| ≤ 0.66 R_env(t)` during Armijo descent) so outer `TE` cells maintain a closed mural monolayer (`lumen_wall_fraction ≤ 10⁻⁸` at every epoch). The `slit_conductance_null` arm is not given a single 3D compartment: its water stays in the distributed contact network.

---

## 4. Eight matched Stage 6 arms and verification gates

Within each history (`h1308, h1309, h1310`), run identical division schedules across eight arms:
1. `no_cavity`: `J_pump = 0`, dividing `1 → 64` tissue, direct cell–cell `F` signaling (`m = n`).
2. `unsealed_tj_ko`: Intact `J_pump`, tight-junction sealing disabled (`S_TJ ≡ 0`), testing whether emergent sealing is necessary for cavitation.
3. `reduced_inflation`: `50%` pump (`0.5 J_pump`), uniform mechanics, apically insulating lumen (`m = n`).
4. `hydraulics_only`: Intact `J_pump`, uniform mechanics (`γ_e = γ_0`, `Γ_{i,lum} = 0.85`, `Γ_{ij} = 0.70`), apically insulating lumen (`m = n`), plus reversed `-1%` initial pocket perturbation check.
5. `two_way_coupled`: Intact `J_pump`, direct `F` signaling (`m = n`), and live `ICM` `N/G` feedback (`ρ_i = tanh(ln(N_i / N_unif))` on `ICM` cells, `0` on `TE` cells): contact Laplace modulus `γ_{ij} = γ_0 [1 + 0.22 (ρ_i + ρ_j)/2]` during hydraulic competition (`softer G-enriched contacts`), plus 3D `ICM`–lumen wetting `Γ_{i,lum} = 0.85 (1 + 0.35 ρ_i)` and homotypic `ICM` adhesion `Γ_{ij} = 0.70 (1 − 0.20 ρ_i ρ_j)`, plus reversed `-1%` pocket perturbation check.
6. `two_way_shuffled`: Exact instantaneous `ICM` `ρ` vector applied through the cyclic derangement `π(a) = (a + 1) mod n_icm` (`π(a) ≠ a`).
7. `luminal_fgf_pool`: Exact mechanics of `hydraulics_only` coupled to an `(n + 1)`-th luminal `F` compartment (`E_lum(t) = η V_cav(t)`, roof conductance `g_scale a_scale A_{i,lum}` restricted to `ICM` roof faces, `Q_lum(onset) = 0`, conservative volume dilution `θ_lum = 0`).
8. `slit_conductance_null`: Exactly `hydraulics_only` (intact pump, emergent seal, uniform tension) except the Plateau-border conductance is multiplied by `2.15 × 10⁻⁶` (the resolved wide-slit value). Distributed microlumens only; no single 3D compartment. **Descriptive readout, not a gate:** `t_dominant`, final pocket count and largest share. A dominance-free result here means Stage 6 dominance cannot be claimed beyond the assumed conductance.

Coarse-clock and `BDF` replays of arms without live `N/G` feedback reuse the fine run's hydraulic and mechanical trajectory and re-integrate only the regulatory network. The two live-feedback arms (`two_way_coupled`, `two_way_shuffled`) are re-integrated end to end on every clock.

### Verification gates and primary scores
- **Numerical & conservation gates:** Require `100%` pass on: (i) Laguerre volume error `< 10⁻⁹` and face reciprocity `< 10⁻¹¹` at all epochs; (ii) strict outer-envelope containment `lumen_wall_fraction ≤ 10⁻⁸` at **every** cavity epoch across all `3` histories; (iii) exact division water & `[V N, V G, Q_F]` transfer conservation `< 10⁻¹²` and cumulative `F` ODE flux residual `< 10⁻⁷`; (iv) two-clock agreement (`Radau` coarse `1e-7/1e-9` vs. fine `1e-9/1e-11`, plus `BDF` `1e-9/1e-11` on `h1308`) with `0` `ICM` endpoint label mismatches; (v) `unsealed_tj_ko` final `f_cav < 0.005`; (vi) in each cavity arm, `t_seal < t_inflate < t_commit` and a resolved `t_dominant` (the last is a gate on the assumed-conductance model only). Failed gates are reported, never rerun with changed settings.
- **Biological & cohort readouts:** Report `(t_seal, t_inflate, t_dominant, t_commit)` per history, `ICM` `N_high / G_high / intermediate` proportions across `(0.15, 0.85), (0.20, 0.80), (0.25, 0.75)`, `32 → 64` `ICM`-mother daughter retention at birth and `t = 36.0`, blastocoel-roof `G_high` (`PrE`) area share, two-way 3D cavity centroid steering `||x_cav^2w − x_cav^1w|| / R_env`, same-pocket inward expansion residual against `e_hat(t) = |e(t_0) + r(t_0)/R(t_0) − r(t)/R(t)|`, and power-based sample-size calculation (`N_histories` for `80%` power at `α = 0.05`) from between-history SD across `h1308–h1310`.

### Forecasts for the null arm (frozen before the cohort runs)

| | Forecast | p |
|---|---|---:|
| S1 | `slit_conductance_null`: no history reaches `t_dominant` by `t = 36` | 0.90 |
| S2 | `slit_conductance_null`: final largest pocket share below `0.10` in all three histories | 0.80 |
| S3 | `slit_conductance_null`: total water (`final_f_cav`) within `0.02` of `hydraulics_only` in all three histories (pumping is unaffected by transport) | 0.75 |
