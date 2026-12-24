# Do realistic fluid mobility and osmotic pumping rescue shared-cell dominance?

**Yes—and outer cortical stiffness still acts as a clean mechanical switch.** Scaling radial lubrication conductance to physically bounded water-to-cortex fluidity (`Λ = 3 × 10⁴`) and adding transmembrane hydro-osmotic pumping drove a `±1%` initial imbalance in the compliant shared-cell fixture (`1.08`) to **84.94% single-pocket share by `t = 36`**, crossing the registered `≥ 80%` sustained dominance criterion at **`t = 32.5`** (`82.30%` and dominance at **`t = 33.0`** even with hard-port shutoff and no residual cleft film). Under the exact same fluidity, pumping, and initial imbalance, the stiffer exterior (`0.62`) completely suppressed coarsening and equalized all three pockets to **33.333%**. [Frozen protocol](blastocyst_pumped_shared_cells_protocol.md) · [Results](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-pumped-shared-cells-v2/summary.json) · [Initial `Λ ≤ 10⁴` screen](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-pumped-shared-cells-v1/summary.json)

## Why the unpumped unit-viscosity fixture stalled—and what separates the mechanisms

In the [unpumped shared-cell test](blastocyst_shared_cells_assessment.md), luminal Poiseuille conductance was evaluated at unit dimensionless viscosity (`g_0 = 1.45 × 10⁻⁵`), implicitly assigning luminal water the same timescale as cortical rim remodeling (`T_0 ≈ 600 s` per unit when `6 h` maps to `36` model units). For mammalian blastomere scales (`L_0 ≈ 10 µm`, `γ_0 ≈ 0.5 mN/m`, `P_0 = 50 Pa`, `μ_w = 10⁻³ Pa·s`), raw water fluidity is `P_0 T_0 / μ_w = 3 × 10⁷`; attenuating by `(h_slit / d_0)³ ~ 10⁻³–10⁻²` for nanometric intercellular cleft constrictions places effective branch mobility enhancement around `Λ ~ 10³–3 × 10⁴`.

Running the factorial panel over `t ∈ [0, 36]` separates the roles of branch fluidity `Λ`, a `2%` residual intercellular film down to the `0.02 V_0` floor, active solute pumping (`j_pump = 6 × 10⁻⁴`, `L_p = 0.05`), and outer cortical compliance:

| Preparation (`s = +1`, `t_end = 36.0`) | Exterior | Fluidity `Λ` | Largest end share | Total water / initial | Sustained `≥ 80%` dominance |
|---|---|---:|---:|---:|---|
| Compliant, pumped + film | `1.08` | `1` | `33.60%` | `2.170×` | None |
| Compliant, pumped + film | `1.08` | `10³` | `34.28%` | `2.170×` | None |
| Compliant, closed, hard port | `1.08` | `10⁴` | `59.38%` | `1.000×` | None |
| Compliant, pumped + film | `1.08` | `10⁴` | `67.75%` | `2.161×` | None (still rising at `t = 36`) |
| Compliant, closed, hard port | `1.08` | `3 × 10⁴` | `63.43%` | `1.000×` | None (stranded `18.3%` per loser) |
| Compliant, closed + film | `1.08` | `3 × 10⁴` | `77.82%` | `1.000×` | None (nears `80%` without swelling) |
| Compliant, pumped, hard port | `1.08` | `3 × 10⁴` | **82.30%** | `2.134×` | **Yes, from `t = 33.0`** |
| Compliant, pumped + film | `1.08` | `3 × 10⁴` | **84.94%** | `2.134×` | **Yes, from `t = 32.5`** |
| Compliant, pumped + film, fixed rims | `1.08` | `3 × 10⁴` | `33.33%` | `1.741×` | None (equalizes without rim spreading) |
| Stiff, closed, hard port | `0.62` | `3 × 10⁴` | `33.34%` | `1.000×` | None (equalizes) |
| Stiff, pumped + film | `0.62` | `3 × 10⁴` | `33.33%` | `1.701×` | None (equalizes) |

Three physical conclusions follow directly from this table:

1. **Unrelaxed initial rims shed transient contrast unless mobility and rim spreading cooperate.** Starting all rims at `b = 0.55` begins on the fixed-rim positive-slope branch (`+8.71`) before rims relax onto the negative-slope branch (`−2.39`), dissipating roughly four-fifths of the initial `1%` volume bias during `t < 0.2`. At `Λ = 10⁴` the winning pocket accelerates strongly (`67.75%` by `t = 36`), and at `Λ = 3 × 10⁴` it crosses `80%` inside the `36`-unit window (`t = 32.5`).
2. **Active pumping and residual cleft films overcome hard-port stranding independently and synergistically.** At `Λ = 3 × 10⁴` with fixed water and hard port closure (`b = 0.45`), losing pockets disconnect with `18.28%` of total water stranded in each (`63.43%` winner). Adding a `2%` residual cleft film drains losers further (`77.82%` winner at fixed water), while hydro-osmotic pumping swells the winning cavity (`2.134×` total water) so even hard-port closure reaches `82.30%` (`84.94%` with both).
3. **The shared-cell compliance switch holds across four decades of fluidity.** Neither pumping nor high branch mobility creates a false positive when outer caps are stiff (`0.62`) or rims are immobilized (`fixed`): every stiff or fixed-rim mobile-fluid run relaxes toward `1/3` share (`33.33%–33.34%`). [Trajectories](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-pumped-shared-cells-v2/pumped_shared_cells.png)

## Verification and scope

All **548 registered checks passed** across 64 preparations (`Radau` coarse and fine clocks on every arm plus independent `BDF` integration on eight key `Λ ∈ {10⁴, 3 × 10⁴}` arms). Global and local water residuals stayed below `7.56 × 10⁻¹⁵`, solute residuals below `3.86 × 10⁻¹⁵`, and open-system work–energy residuals `|E(t) − E(0) + D_wall + D_fluid − W_osm| / E(0)` below `3.81 × 10⁻¹⁴` with non-negative wall and fluid dissipation throughout. Independent `BDF` endpoint shares agreed with fine `Radau` within `8.43 × 10⁻¹⁰` and matched dominance crossing times identically (`32.5` and `33.0`). Reversal symmetry (`s = +1` vs. `−1`), cyclic label equivariance (`3.90 × 10⁻¹¹ V_0`), closed equilibrium invariance, and pumped equal-volume symmetry all held to tolerance. Watertight oriented `48 × 32` 3D cell meshes reconstructed every `fine` endpoint at `Λ ∈ {10⁴, 3 × 10⁴}` within `0.0043%` cell-volume error and `0.1308%` lens-volume error without geometric censoring. The prism scaffold remains a three-cell local motif; whole-embryo 64-cell network topology and outer tight-junction sealing are tested separately. [Producer](../benchmarks/blastocyst_pumped_shared_cells.py) · [Unit tests](../tests/test_blastocyst_pumped_shared_cells.py)
