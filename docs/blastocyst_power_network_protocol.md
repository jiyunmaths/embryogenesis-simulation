# Whole-embryo 64-cell power-diagram contact networks and hydraulic coarsening

## Why voxel Hermite-sum topology failed—and geometric reconstruction

In the [Stage 2 voxel topology check](blastocyst_contact_network_assessment.md), summing Hermite occupancies `∑_i φ_i²(3 − 2φ_i)` across archived 64-cell checkpoints (`fresh-spatial-cue-inheritance-v1/h1301..h1306` and `zygote-to-tissue-v2/zero` for `h1307`) produced `0/7` qualifying histories (`0` stable buried contacts). Because diffuse repulsion (`3.0`) and finite interface width (`0.085 ≈ 2.28 dx`) keep peak phase height near `max φ_i ≈ 0.74`, super-quadratic `h(φ)` drops below `0.4` along three- and four-cell junctions even when the linear tissue sum `∑_i φ_i > 0.35` has **zero interior holes**.

To reconstruct a watertight 64-cell contact complex without artificial bath tunnels:

1. **Exact phase-field moments:** On `[-extent, +extent]³` (`dx = 2 · extent / grid`), compute cell occupancy volumes `V_i = ∫ h(φ_i + carry_i) d³x` (verified against archived `reg_v` within `10⁻⁹`), occupancy centroids `s_i = ∫ x h(φ_i + carry_i) d³x / V_i`, and whole-tissue exterior principal axis ratio `√(λ_max / λ_min)` from the occupancy-weighted spatial covariance of `∑_i h(φ_i + carry_i)`. Record enclosed low-phase voxels inside `∑_i (φ_i + carry_i) > 0.20` and require a single connected tissue shell (`1` component) enclosing `< 1%` void fraction of envelope volume.
2. **42-face golden-spiral outer envelope and damped Newton volume matching:** Around the volume-weighted centroid `x_0`, place `42` golden-spiral unit normals `u_m` at offsets `x_0 · u_m + max_i ((s_i − x_0) · u_m + r_nn,i)`, where `r_nn,i = 0.5 · median_NN(s) · (V_i / V̄)^(1/3)` defines enclosing polyhedron volume `V_env`. Solve for Laguerre weights `w` (`w_63 = 0`) by exact Newton iteration (`dV/dw` from `embryo/power_partition.py`) until `max_i |V_i^power / V_env − V_i / ∑_k V_k| < 10⁻¹⁰` and reciprocal shared-face disagreement `< 10⁻¹²`.
3. **Topological classification:** Cells with `wall_area == 0` are **enclosed inner (`ICM`)** cells; cells with `wall_area > 0` are **outer (`TE`)** cells. Retain shared polygonal faces with area `> 10⁻⁶`; mark a face **rim-exposed** if any vertex lies within `10⁻⁶` of the outer envelope and **strictly buried** otherwise. Require Pearson correlation `r > 0.70` between reconstructed face areas `A_ij` and archived phase-field chemical conductances `reg_g`.

## Nested hydraulic and mechanochemical assays

### 1. Six-pocket mixed patch completion (`histories 1301–1307`)

Extract the lexicographically first buried-to-exposed contact pair meeting at an interior three-cell triple junction (`L_ijk > 10⁻⁵`), expand by breadth-first search to `6` contacts, vent only the selected exposed contact, and execute the exact [Stage 2 `blastocyst_contact_network` panel](blastocyst_contact_network_protocol.md) (`DOP853` coarse/fine + `0.5%` floor sensitivity across `sealed`, `leaky`, `blocked`, `leak_only`, `±1` signs, and `equal`).

### 2. Whole-embryo (~330-pocket) Plateau-border coarsening (`histories 1301–1307`)

Deduplicate contact-polygon vertices (`10⁻⁵` tolerance) to form the 3D foam's passive 1-skeleton of Plateau-border segments (`g_seg = 450π L̄ / max(L_e, 10⁻³)`). Couple each contact pocket `p` equally to its polygon vertices through port conductance `g_port = 320π` (`Kirchhoff Schur complement` `K_eff`). Evolve dimensionless pocket water volumes (`V_* = 4π/3`, `u_p = V_p / V_*`) over `t ∈ [0, 36]` (`0.2`-unit samples) under the smooth disjoining-regularized Young–Laplace law:

- `p_p(V_p) = γ_p (u_p − u_min) / (u_p^(1/3) (u_p + u_core))` with `u_min = 0.01`, `u_core = 0.10`.
- `q_pump,p(V_p) = j_pump · 4π u_p^(2/3) · (u_p − u_min)² / ((u_p − u_min)² + u_min²)` with `j_pump = 0.015`.

Seed initial volumes without choosing a side by hand from normalized contact-area contrast `r_p(0) = 1 + 0.01 s z̃(A_p)` (`|z̃|_max = 1`, `∑_p V_p(0) = N_p V_*`). Across `h1301–h1307`, integrate with analytical-Jacobian `BDF` at coarse (`rtol = 1e-6, atol = 1e-8`) and fine (`rtol = 1e-8, atol = 1e-10`) tolerances:

- `backbone_sealed_unif` (`γ_p = 2`, outer vertex leak `l_v = 0`, `s = +1`): continuous Plateau-border backbone with sealed apical tight junctions.
- `backbone_leaky_unif` (`γ_p = 2`, unsealed outer vertices `l_v = 2.0`, `s = +1`): tests blastocoel loss without outer tight-junction sealing.
- `pinched_sealed_unif` (`γ_p = 2`, `s = +1`, contact-line-graph channels `g_e = 12π (L_e / L̄) G(V_u) G(V_v)` with `G(V) = (u − u_min)² / ((u − u_min)² + 0.05²)` and no passive Plateau-border bypass): tests whether severing three-cell junctions when two-cell faces drain arrests coarsening in a multi-pocket foam.
- Controls on `h1307` (`zero`): `equal` (`s = 0`), reversed contrast (`s = −1`), `blocked` (`g_port = 0`), and independent `LSODA` integration.

### 3. Identity-modulated `N/G` mechanics vs. uniform hydraulics (`history 1307`: `zero`, `plus`, `minus`)

On `zygote-to-tissue-v2/{zero, plus, minus}`, compute cell tension `γ_i = 1 + c_g tanh(ln(N_i / N_*))` (`γ_p = γ_i + γ_j`) from the archived `feedback_spec` (`c_g = 0.25`, `n_star`) and `reg_amounts_1` `N` concentrations. Run `backbone_sealed_NG` from both `±1%` area-seeded (`s = +1`) and equal (`s = 0`) starting volumes. Score sustained **dominance** (`≥ 80%` of total embryo lumen water in one pocket for three consecutive `0.2`-unit samples with `total_water ≥ 0.5 V_tot(0)`), internal 3D cavity eccentricity `||x_cav − x_0|| / R_env` vs. exterior envelope axis ratio, `N/G`-induced 3D cavity shift `||x_cav^NG − x_cav^unif|| / R_env`, and bordering cell `N` vs. `G` concentrations. Require water budget residuals `< 10⁻⁷`, strictly positive pocket volumes, coarse/fine share agreement `< 0.5` percentage points, and `LSODA` endpoint agreement `< 0.1` percentage points.
