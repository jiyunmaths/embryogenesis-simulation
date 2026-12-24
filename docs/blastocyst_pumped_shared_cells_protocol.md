# Fluid-to-cortex timescale scaling and hydro-osmotic pumping in shared cells

## Question and physical scaling

In the [unpumped shared-cell test](blastocyst_shared_cells_assessment.md), a compliant exterior made the relaxed pressure–volume slope negative (`−2.39`), while a stiffer exterior made it positive (`+0.89`). Yet the largest pocket gained only `0.00037` percentage points by `t = 36` (`0.336` points by `t = 20,000`) because branch Poiseuille conductance was evaluated at unit dimensionless fluid viscosity (`g_0 = 1.45 × 10⁻⁵`), implicitly giving luminal water the same viscosity scale as cortical rim deformation. For a mouse blastomere (`L_0 ≈ 10 µm`, `γ_0 ≈ 0.5 mN/m`, `P_0 = γ_0/L_0 = 50 Pa`, `6 h` mapped to `36` model units so `T_0 = 600 s`, water viscosity `μ_w = 10⁻³ Pa·s`), the raw fluidity scale is `P_0 T_0 / μ_w = 3 × 10⁷`; allowing `(h_slit / d_0)³ ~ 10⁻³–10⁻²` for nanometric cleft constrictions ([Dumortier drainage screen](dumortier_drainage_assessment.md)) places effective branch mobility enhancement around `Λ ~ 10³–3 × 10⁴`.

In addition, when total water is fixed and a branch closes hard at `b = 0.45`, each losing pocket disconnects with roughly `18%` of total water still stranded inside, capping the winner below `80%`. Two physical mechanisms can overcome that stranding: (1) a narrow residual intercellular cleft film that conducts down to the `2% V_0` floor, and (2) active solute pumping with transmembrane water inflow that swells the winning pocket relative to any pinched-off remnants.

## Preparation and factorial arms

Reuse the exact three-cell equilateral prism, spherical-lens surface energy (`γ = 0.6025`, `A_bond = 1.2`), exterior circular caps (`stiff = 0.62`, `compliant = 1.08`), constant cell-volume coupling, rim mobility `6`, starting rim radii `0.55`, base lens volume `V_0`, and `±1%` initial volume contrast `(1 + 0.01 s, 1, 1 − 0.01 s) V_0` from [blastocyst_shared_cells_protocol.md](blastocyst_shared_cells_protocol.md).

Extend branch conductance and pocket mass balances over the developmental window `t ∈ [0, 36]` (`0.1`-unit regular samples plus exact event times):

1. **Fluidity multiplier `Λ ∈ {1, 10³, 10⁴, 3 × 10⁴}`:** Scale radial lubrication conductance as `g_lub_scaled = Λ g_lub(b_i, d_i)`.
2. **Residual cleft film (`no_film` vs. `film`):** In `film` arms, add `g_film(v_i) = 0.02 Λ g_lub(0.55, d_0) clip((v_i / V_0 − 0.02) / 0.08, 0, 1)` so an almost-closed contact retains a `2%`-conductance thin liquid path down to the `0.02 V_0` floor where it smoothly vanishes.
3. **Hydro-osmotic pumping (`closed` vs. `pumped`):** Set bath osmolarity `1` and initialize solute at osmotic–hydrostatic equilibrium `m_i(0) = (1 + p_eq) V_i(0)`, where `p_eq` is the equal-`V_0` pressure for that exterior compliance (`0` initial transmembrane flux). On wetted lens surface `A_wet,i = 2π(b_i² + d_i²)`, inward water flux is `Q_bath,i = A_wet,i L_p (m_i / V_i − 1 − p_i)` and solute pumping is `J_pump,i = A_wet,i j_pump`, with `L_p = 0.05, j_pump = 0.0006` in `pumped` arms and `0, 0` in `closed` arms.

Run the matched panel across both exterior compliances (`compliant = 1.08`, `stiff = 0.62`):
- `closed`, `no_film` at `Λ ∈ {1, 10³, 10⁴, 3 × 10⁴}` (`s = +1, −1`).
- `closed`, `film` at `Λ ∈ {10⁴, 3 × 10⁴}` (`s = +1, −1`).
- `pumped`, `no_film` at `Λ ∈ {10⁴, 3 × 10⁴}` (`s = +1, −1`).
- `pumped`, `film` at `Λ ∈ {1, 10³, 10⁴, 3 × 10⁴}` (`s = +1, −1`).
- Controls at `Λ ∈ {10⁴, 3 × 10⁴}, pumped, film`: equal starting volumes (`s = 0`), blocked inter-pocket channels (`g = 0` at `s = +1`), fixed rims (`mobility = 0` at `s = +1`), and cyclic label shift (`cycle = 1` at `s = +1`, `compliant`).

## Verification and decision criteria

Integrate with `Radau` at coarse (`max_step = 0.25`, `rtol = 1e-8`, `atol = 1e-11`, `24`-point quadrature) and fine (`max_step = 0.10`, `rtol = 1e-10`, `atol = 1e-13`, `48`-point quadrature) settings, plus independent `BDF` integration on key mobile `+1` arms. Track cumulative transmembrane water, pumped solute, wall dissipation, fluid dissipation, and osmotic pressure-volume work `∫ ∑ p_i Q_bath,i dt`.

Require at all samples:
- Global and local water and solute conservation residuals `< 10⁻⁸` relative to initial totals.
- Thermodynamic work–energy balance `|E(t) − E(0) + D_wall(t) + D_fluid(t) − W_osm(t)| / E(0) < 10⁻⁷` and non-negative dissipations.
- Coarse/fine/BDF agreement within `0.1` percentage points in pocket shares at `t = 12` and endpoint, and within `0.05` time units on dominance crossing.
- Exact equilibrium invariance (`< 10⁻⁹ V_0`) for closed equal/blocked controls, exact symmetry (`< 10⁻⁹`) of equal pumped arms, reversal equivariance (`< 10⁻⁸`), cyclic equivariance (`< 10⁻⁷ V_0`), and closed oriented 3D cell meshes (`< 0.5%` cell and lens volume error at `48 × 32`) on `fine` endpoints.

Score **dominance** when one pocket holds `≥ 80%` of total lumen water for at least three consecutive `0.5`-unit observations while total water is at least `V_total(0)`. Compare `compliant` vs. `stiff` exteriors at identical parameters to test whether outer cortical stiffness still gates coarsening on developmental timescales.
