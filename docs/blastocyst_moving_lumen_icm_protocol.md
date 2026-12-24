# Moving-seed 64-cell blastocoel inflation and three-objective ICM coupling

## Motivation and scope

The [whole-embryo 64-cell power-network study](blastocyst_power_network_assessment.md) established that sealed apical tight junctions and continuous three-cell Plateau-border conduits coarsen unbiased `±1%` contact-area pockets into one dominant off-center cavity in `6/7` archived histories (`98.98–98.99%` share), while [September `S-BIAD1193` 3D tracking](blastocyst_september_screen_assessment.md) showed enclosed mouse blastocoels nucleating peripherally (`eccentricity 0.746–0.769`) and migrating inward (`0.292–0.393`) as they expand. However, Stage 4a held blastomere positions and contact areas fixed. Completing Stage 4b and Stage 6 of the [blastocyst test plan](blastocyst_test_plan.md) requires letting an explicit 3D fluid lumen inflate inside the 64-cell foam, displace blastomeres, cleave cell–cell signaling interfaces, form a genuine blastocoel roof on the enclosed inner cell mass (`ICM`), and couple in one- and two-way configurations to conservative `NANOG / GATA6 / ligand` (`N, G, F`) dynamics (`embryo/extracellular_amount.py`) while keeping pumped osmolyte distinct from signaling ligand.

All four November `S-BIAD1193` evaluation embryos (`201123_*`) remain unopened.

## Cohort and Stage 4a hydraulic provenance

Evaluate all seven archived 64-cell developmental endpoints (`fresh-spatial-cue-inheritance-v1/h1301..h1306` and `zygote-to-tissue-v2/zero` for `h1307`). At `t = 0`, reconstruct the watertight 64-cell power diagram inside the 42-normal golden-spiral convex envelope (`reconstruct_power_embryo`):

1. **Topological `ICM` vs. `TE` partition:** Define enclosed `ICM` cells independently of marker state by `wall_area == 0` (`10–14` cells per embryo) and outer `TE` cells by `wall_area > 0` (`50–54` cells).
2. **Stage 4a hydraulic seed (`compartment 64`):** Place initial lumen seed `s_64(0)` at the polygon centroid of the fine-tolerance sealed Plateau-border winning contact (`backbone_sealed_unif_+1` in `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-power-network-v3/summary.json`, verified by SHA-256 provenance: `[76, 78]` in `h1301`, `[113, 124]` in `h1302`, `[73, 98]` in `h1303`, `[69, 82]` in `h1304`, `[75, 78]` in `h1305`, `[66, 96]` in `h1306`, `[98, 113]` in `h1307`).

## 65-compartment moving-seed Laguerre mechanics

At prescribed lumen volume fraction `f_cav ∈ [0, 0.25]` of total enclosed blastocyst volume, living blastomeres conserve their relative phase-field volumes `(1 − f_cav) V_i^pf / ∑_{k=0}^{63} V_k^pf` while fluid compartment `64` occupies `f_cav`. Because transmembrane water uptake swells total enclosed volume without inflating cytoplasmic volumes, scale the 42-face outer envelope around initial tissue centroid `x_0` by `λ(f_cav) = (1 − f_cav)^(-1/3)`, compute exact polyhedral envelope volume `V_env(f_cav)` and volume-equivalent radius `R_env(f_cav) = (3 V_env / (4π))^(1/3)`, and solve for Laguerre weights `w ∈ R^65` (`w_64 = 0`) via damped Newton iteration on exact power-cell volume derivatives until `max_i |V_i − V_i^target| / V_i^target < 10⁻⁹` (`V_i > 0` for all `65` compartments; reciprocal face disagreement `< 10⁻¹¹`).

Define total polyhedral interfacial energy

$$
E(\mathbf{s}, \mathbf{w}(\mathbf{s})) = \sum_{0 \le i < j \le 64} \Gamma_{ij} A_{ij} + \sum_{i=0}^{64} W_i A_{i,\mathrm{wall}},
$$

with uniform baseline coefficients: cell–cell `Γ_ij^0 = 0.70` (`i, j < 64`), cell–lumen `Γ_{i,64}^0 = 0.85` (`i < 64`), cell–outer-wall `W_i = 1.00` (`i < 64`), and lumen–outer-wall `W_64 = 1.80` (keeping the blastocoel enclosed inside the trophectoderm-like shell). Compute the exact volume-constrained gradient by solving the adjoint system `(∂V / ∂w)^T λ = ∂E / ∂w` (`λ_64 = 0`) and evaluating `∇_s E|_V = ∂E / ∂s − (∂V / ∂s)^T λ` with local halfspace pruning (`slack ≤ 8 × 10⁻³` verified against unpruned full-Newton finite differences in unit tests). Advance all `65` seeds by Armijo backtracking descent (`initial step_dt = 0.08`, sufficient decrease `10⁻⁴ ||∇_s E|_V||²`): `1` relaxation step at pre-commitment epochs (`k ∈ {0, 1}`) and `2` steps at post-onset epochs (`k ∈ {2, 3, 4, 5}`).

## Conservative ICM `N/G/F` coupling and seven matched arms

Extract archived `AmountRegulatoryNetwork` parameters (`eta`, `theta`, `alpha`, `K`, `tau_g`, `tau_f`, `length_squared`), `reg_v`, `reg_q`, `reg_u`, and `f_init = reg_initial_ligand[0]` from each checkpoint. Calibrate `g_scale = median(reg_g / A_ij(0))` over positive contact pairs (`> 10⁻⁴`). At epoch `k`, map polyhedral face areas back to conserved blastomere reference area units via `a_scale^(k) = (V_env(0) / V_env(f_cav^(k)))^(2/3)` so `G_ij^(k) = g_scale · a_scale^(k) · A_ij^(k)` (`i, j ∈ ICM`); contacts cleaved by lumen expansion (`A_ij^(k) = 0`) lose direct chemical conductance automatically.

Initialize all `ICM` cells without bias (`0.0%` contrast) at single-cell homogeneous steady state `(N_unif, G_unif)` (`RegulatoryNetwork.uniform()`) and pericellular `F_i(0) = f_init` (`100%` uncommitted `intermediate` at `t = 0`). Integrate over `t ∈ [0, 36]` (`0.5`-unit samples) across `6` coupled epochs of `Δt = 6.0` (`[0, 6], [6, 12], [12, 18], [18, 24], [24, 30], [30, 36]`), conserving extensive amounts `[V N, V G, Q_F]` strictly across every epoch geometry update (`no clipping or renormalization`):

1. `no_cavity`: Static `t = 0` 64-cell geometry (`f_cav = 0`), direct `ICM` contact signaling (`m = n_icm`).
2. `reduced_inflation`: Matched `50%` lumen-expansion schedule `f_cav ∈ {0.01, 0.03, 0.06, 0.085, 0.105, 0.125}`, uniform tensions, direct contact signaling (`m = n_icm`).
3. `hydraulics_insulating`: Intact expansion schedule `f_cav ∈ {0.02, 0.06, 0.12, 0.17, 0.21, 0.25}`, uniform tensions, direct contact signaling (`m = n_icm`, zero ligand leakage into cavity water).
4. `luminal_reservoir`: Exact mechanical trajectory of `hydraulics_insulating`, coupled to an explicit `(n_icm + 1)`-th source-free luminal `F` compartment (`m = n_icm + 1`) with capacity `E_lum(t) = η (∑_{k=0}^{63} V_k^pf) f_cav / (1 − f_cav)`, roof exchange conductance `G_{i,lum}^(k) = g_scale · a_scale^(k) · A_{i,64}^(k)`, initial pumped-water ligand `Q_lum(0) = 0`, and **zero bulk luminal decay** (`θ_lum = 0`, pure conservative volume dilution).
5. `luminal_sink`: Identical to `luminal_reservoir`, except luminal bulk clearance matches pericellular decay (`θ_lum = θ = 0.5`).
6. `two_way_wetting`: Intact expansion `f_cav ∈ {0.02, 0.06, 0.12, 0.17, 0.21, 0.25}`, direct contact signaling (`m = n_icm`), and live mechanochemical feedback at each epoch `k ≥ 1`: from current `ICM` response `ρ_i = tanh(ln(N_i / N_unif))`, update `ICM`–lumen wetting tension `Γ_{i,64} = Γ_{i,64}^0 (1 + 0.35 ρ_i)` and `ICM`–`ICM` tension `Γ_ij = Γ_ij^0 (1 − 0.20 ρ_i ρ_j)`.
7. `two_way_shuffled`: Matched permutation control applying the exact instantaneous vector `ρ` at each epoch `k ≥ 1` through the fixed cyclic derangement `π(a) = (a + 1) mod n_icm` (`π(a) ≠ a`), preserving the tension multiset while breaking cell-intrinsic `N/G ↔ surface energy` alignment.

## Outcomes and verification gates

Integrate every history-by-arm trajectory with analytical-Jacobian `Radau` at **coarse** (`rtol = 1e-7, atol = 1e-9`) and **fine** (`rtol = 1e-9, atol = 1e-11`) tolerances, plus independent **`BDF`** (`rtol = 1e-9, atol = 1e-11`) on `h1301` and `h1307`. With a cavity, the prescribed inflation begins at `t = 0`. Sealing time is undefined because the model supplies the outer boundary.

Score each cell's commitment as the first saved sample from which it keeps its own final non-intermediate label at `(0.20, 0.80)` through `t = 36`. Score `t_commit` at the first sample when at least 80% of cells meet that rule. Record `null` if the history never reaches the threshold, and report how many histories reached it alongside their conditional mean. Require all clocks to agree on endpoint labels and these sampled commitment times. Record:

- **Shape:** `f_cav(t)`, 3D cavity centroid eccentricity `||x_cav(t) − x_0|| / R_env(t)`, outer envelope axis ratio, mean blastomere displacement, cleaved embryo/`ICM` contact counts, and two-way cavity steering `||x_cav^2w − x_cav^1w|| / R_env`.
- **Signaling:** Pericellular `ICM` `F` coefficient of variation, roof-vs.-deep `ICM` `F` difference (`A_{i,64} > 10⁻⁴` vs. `≤ 10⁻⁴`), and `F_lum(t)` in luminal-pool arms.
- **Identity:** `N_high`, `G_high`, and `intermediate` counts at `(0.15, 0.85)`, `(0.20, 0.80)`, `(0.25, 0.75)`, blastocoel-roof `G_high` (`PrE`) area share `(∑_{i ∈ ICM, G-high} A_{i,64}) / (∑_{i ∈ ICM} A_{i,64})`, and radial sorting gap `(d̄_lum(N-high) − d̄_lum(G-high)) / R_env`.

Require: (i) relative volume error `< 10⁻⁹`, `65/65` positive volumes, and face reciprocity `< 10⁻¹¹` at every epoch; (ii) `ΔE ≥ 0` on every Armijo step; (iii) exact inter-epoch `N, G, F` amount conservation `< 10⁻¹³` and integral extracellular `F` mass-balance residual `< 10⁻⁷` (via augmented cumulative-flux integration); and (iv) coarse/fine `Radau` endpoint concentration difference `< 10⁻⁴`, `0` fate-call mismatches, and `BDF` difference `< 10⁻⁵`.

For every cavity arm and solver clock, measure the area of direct lumen–outer-envelope contact at every accepted epoch after relaxation. The lumen must occupy at most `10⁻⁸` of the envelope surface area at all six epochs to qualify as contained. The no-cavity arm has no containment score. Save all arms and identify failed epochs even if the containment gate fails. Run the seven arms in history 1307 first and use this gate to decide whether to expand the pilot.
