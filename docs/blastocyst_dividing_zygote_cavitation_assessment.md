# Stage 6 fresh dividing-zygote (`1 → 32 → 64`-cell) cavitation and three-objective coupling: assessment

Study `blastocyst-dividing-zygote-cavitation-v1` (2 December 2026).

- **Protocol:** [blastocyst_dividing_zygote_cavitation_protocol.md](blastocyst_dividing_zygote_cavitation_protocol.md) (`sha256: 7cacb68b240258a0...`)
- **Runner:** [blastocyst_dividing_zygote_cavitation.py](../benchmarks/blastocyst_dividing_zygote_cavitation.py) (`sha256: 1ce6fa828bb2e54f...`)
- **Unit tests:** [test_blastocyst_dividing_zygote_cavitation.py](../tests/test_blastocyst_dividing_zygote_cavitation.py) (`56/56` blastocyst tests passing)
- **Outputs:** `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-dividing-zygote-cavitation-v1/` (`protocol.md`, `summary.json`, `dividing_zygote_cavitation_summary.png`)
- **Execution:** CPU only (`3` workers, `nice -n 19`, single-threaded BLAS), `35m 28.8s` (`2124.9 s`), **`202.6 MB` peak RSS**.

---

## 1. Executive summary and conditional-conductance boundary

Three new independent fresh-zygote developmental histories (`h1308`, `h1309`, `h1310`) were evolved from `1` cell to `64` cells (`1 → 2 → 4 → 8 → 16 → 32 → 64` via pure 3D Hertwig long-axis cleavage) and matured to `t = 36.0` across eight matched arms, passing **`256/256` numerical, conservation, containment, timing, and cross-clock checks** (`24/24` fine trajectories independently verified, `0` audit failures).

In keeping with the resolved-conductance audit ([blastocyst_resolved_conductance_noise_assessment.md](blastocyst_resolved_conductance_noise_assessment.md)), all results are separated into **conductance-independent** findings and **assumed-conductance-conditional** findings:

1. **Conductance-independent findings (hold regardless of Plateau-border conductance):**
   - **Emergent outer sealing (`t_seal`):** Outer tight-junction sealing (`S_TJ ≥ 0.65`, driven purely by outer-surface exposure `f_ext` and blind to cell address and `N/G`) emerges at **`t_seal = 7.0`** in `3/3` histories. Disabling the seal (`unsealed_tj_ko`) blocks net fluid retention (**`final_f_cav = 0.0003`** across `3/3` histories vs. `0.244–0.256` sealed; `0` resolved pockets).
   - **Developmental milestone ordering (`t_seal < t_inflate < t_commit`):** Holds in `15/15` sealed cavity runs: outer sealing (`t_seal = 7.0`) precedes ≥2% cavity inflation (`t_inflate = 10.0–11.0` intact; `13.0` reduced), which occurs during the asynchronous `32 → 64` division wave while `ICM` progenitors remain uncommitted, preceding persistent `ICM` fate commitment (`t_commit = 15.0`).
   - **Unbiased `1 → 64` `ICM` `N/G` split and daughter retention:** With zero added chemical noise and unchanged archived `h1301` constants, all `24/24` trajectories resolve `12–14` enclosed `ICM` cells cleanly (`0` intermediates across all three bands `(0.15, 0.85)`, `(0.20, 0.80)`, `(0.25, 0.75)`): `7.33 N_high / 5.67 G_high` without cavity vs. `7.00 N_high / 6.00 G_high` with full inflation (`+1 G_high` flip in `h1310` only). Across the `32 → 64` wave, `100%` of `ICM` daughters born to already-resolved `32`-cell `ICM` mothers retain their mother's fate at `t = 36.0` (`12/12` in `two_way_coupled`, `10/10` in `no_cavity`), and `100%` (`11/11`) of `ICM–ICM` sister pairs are fate-concordant.
2. **Slit-conductance null (`slit_conductance_null`, `2.15 × 10⁻⁶ × assumed`, all 3/3 frozen forecasts S1–S3 held; Brier `0.0375`):**
   - Scaling Plateau-border conductance to the resolved wide-slit value retains the same total pumped water (`final_f_cav = 0.2560` in `3/3` histories, within `0.012` of `hydraulics_only`), **but `0/3` histories reach single-cavity dominance (`t_dominant = None`)**: fluid stays fragmented across **`162–173` resolved pockets** with a maximum share of **`1.05%–1.28%`**. Single-cavity coarsening in Stage 6 is therefore **strictly conditional on the assumed conductance (`G_CONDUIT_HYD = 120`)**.
3. **Conditional findings under assumed conductance (`G_CONDUIT_HYD = 120`):**
   - **Strict 3D outer-envelope containment:** `max_lumen_wall_fraction = 0.0` (`≤ 10⁻⁸`) at **every** 3D cavity epoch across all `3` histories × `5` cavity arms (`100%` containment, eliminating the `h1303`/`h1307` rim-grazing observed in Stage 4b's static endpoints).
   - **Live two-way `ICM` blastocoel-roof `GATA6-high` (`PrE`) sorting:** `two_way_coupled` achieves **`63.50% ± 12.10%`** roof `PrE` area share (`51.82%, 62.70%, 75.98%`; positive radial sorting gap in `3/3` histories), beating both `hydraulics_only` (**`42.26% ± 19.52%`**, `+21.24%` mean paired gain, `3/3` histories, `d_z = 1.80`) and `two_way_shuffled` (**`45.82% ± 12.85%`**, `+17.68%` mean paired gain, `3/3` histories, `d_z = 1.72`).
   - **Cohort sizing (`80%` power, two-sided `α = 0.05`):** Paired roof-sorting contrasts (`two_way_coupled` vs. `hydraulics_only` or `two_way_shuffled`) require **`N = 5` independent histories**, whereas detecting the small bulk `ICM` `G_high` proportion shift (`+2.78%`, `hydraulics_only` vs. `no_cavity`) would require **`N = 26` histories**.

---

## 2. Qualification, conservation, and numerical verification

| Gate | Requirement | Result |
|---|---|---|
| Total checks (`h1308: 96`, `h1309: 80`, `h1310: 80`) | `100%` pass | **`256 / 256` passed** |
| Independent post-run audit (`verify_saved_summary`) | `0` failures across `24` fine runs | **`24 / 24` verified, `0` failures** |
| Laguerre volume constraint error | `< 10⁻⁹` all epochs | Max `8.69 × 10⁻¹⁰` (`100%` pass) |
| Face area reciprocity error | `< 10⁻¹¹` all epochs | Max `< 10⁻¹⁵` (`100%` pass) |
| Division water & GRN `[V N, V G, Q_F]` remap error | `< 10⁻¹²` | Max `< 10⁻¹⁵` (`100%` pass) |
| Cumulative extracellular `F` ODE flux budget | `< 10⁻⁷` | Max `< 10⁻¹⁴` (`100%` pass) |
| Strict 3D outer-wall containment (`15` cavity runs) | `lumen_wall_fraction ≤ 10⁻⁸` | **`0.0` at every epoch (`15/15`)** |
| Two-clock `Radau` coarse (`1e-7/1e-9`) vs. fine (`1e-9/1e-11`) | Max `N/G` diff `< 10⁻⁴`, `0` label mismatches | **`24 / 24` exact label & `t_commit` match** |
| Cross-solver `BDF` (`1e-9/1e-11`) vs. `Radau` on `h1308` | Max `N/G` diff `< 10⁻⁵`, `0` label mismatches | **`8 / 8` exact label match** |

---

## 3. Slit-conductance null arm and frozen forecast scoring

| History | `slit_conductance_null` `t_inflate` | `t_dominant` | `final_f_cav` (`hydraulics_only`) | Final pockets (`≥ 10⁻³ V_cells`) | Final / max largest share |
|---|---:|---:|---:|---:|---:|
| `h1308` | `8.0` | `None` | `0.2560` (`0.2442`) | `162` | `1.05%` / `1.09%` |
| `h1309` | `8.0` | `None` | `0.2560` (`0.2444`) | `173` | `1.18%` / `1.29%` |
| `h1310` | `8.0` | `None` | `0.2560` (`0.2453`) | `172` | `1.28%` / `1.34%` |

| Forecast | Pre-run statement | `p` | Outcome | Brier term |
|---|---|---:|---|---:|
| **S1** | `slit_conductance_null`: `0/3` reach `t_dominant` by `t = 36` | `0.90` | **Held (`0/3`)** | `0.0100` |
| **S2** | `slit_conductance_null`: final largest pocket share `< 0.10` in `3/3` | `0.80` | **Held (`0.0105–0.0128`)** | `0.0400` |
| **S3** | `slit_conductance_null`: `final_f_cav` within `0.02` of `hydraulics_only` in `3/3` | `0.75` | **Held (`Δ = 0.0107–0.0118`)** | `0.0625` |

**Mean Brier score across S1–S3:** **`0.0375`** (`3/3` held). This confirms directly in the dividing-zygote model that outer tight-junction sealing and osmotic pumping alone generate distributed microlumen swelling, while single-cavity dominance requires transport far above the resolved rigid-slit value (e.g., contact opening).

---

## 4. Cohort outcomes across all eight matched arms (`h1308–h1310`)

| Arm | `t_seal` | `t_inflate` | `t_dominant`* | `t_commit` | `final_f_cav` | Mean `N / G / I` (`0.20–0.80`) | Roof `PrE` share* | `max_wall_frac` | Rank swaps |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `no_cavity` | `7.0` | `None` | `None` | `15.0` | `0.0001` | `7.33 / 5.67 / 0.00` | `—` | `—` | `0` |
| `unsealed_tj_ko` | `None` | `None` | `None` | `15.0` | `0.0003` | `7.33 / 5.67 / 0.00` | `—` | `—` | `0` |
| `slit_conductance_null` | `7.0` | `8.0` | `None` | `15.0` | `0.2560` | `7.33 / 5.67 / 0.00` | `—` | `—` | `3` |
| `reduced_inflation` | `7.0` | `13.0` | `8.0` | `15.0` | `0.1159` | `7.33 / 5.67 / 0.00` | `52.5% ± 13.2%` | `0.0` | `0` |
| `hydraulics_only` | `7.0` | `10.0` | `7.5` | `15.0` | `0.2446` | `7.00 / 6.00 / 0.00` | `42.3% ± 19.5%` | `0.0` | `0` |
| `two_way_coupled` | `7.0` | `10.3` | `7.5` | `15.0` | `0.2476` | `7.00 / 6.00 / 0.00` | **`63.5% ± 12.1%`** | `0.0` | `1` |
| `two_way_shuffled` | `7.0` | `10.0` | `7.5` | `15.0` | `0.2460` | `7.00 / 6.00 / 0.00` | `45.8% ± 12.9%` | `0.0` | `1` |
| `luminal_fgf_pool` | `7.0` | `10.0` | `7.5` | `15.0` | `0.2446` | `7.00 / 6.00 / 0.00` | `42.3% ± 19.5%` | `0.0` | `0` |

*\*Conditional on assumed Plateau-border conductance `G_CONDUIT_HYD = 120`.*

### Key mechanistic readouts
- **Threshold robustness:** In all `24/24` fine runs, `N_high / G_high / intermediate` counts are **identical** across `(0.15, 0.85)`, `(0.20, 0.80)`, and `(0.25, 0.75)` (`0` intermediate cells in every band).
- **Per-history roof sorting (`two_way_coupled` vs. `hydraulics_only` vs. `two_way_shuffled`):**
  - `h1308` (`14 ICM`, `8N/6G`): **`51.82%`** vs. `33.86%` (`+17.96%`) and `43.72%` (`+8.10%`); radial sorting gap `+0.023` vs. `−0.046` and `−0.002`.
  - `h1309` (`13 ICM`, `8N/5G`): **`62.70%`** vs. `28.36%` (`+34.34%`) and `34.15%` (`+28.55%`); radial sorting gap `+0.097` vs. `−0.079` and `−0.016`.
  - `h1310` (`12 ICM`, `5N/7G`): **`75.98%`** vs. `64.58%` (`+11.40%`) and `59.59%` (`+16.39%`); radial sorting gap `+0.085` vs. `+0.020` and `+0.012`.
- **Luminal `FGF` pool (`luminal_fgf_pool`):** Equilibrates luminal ligand to `F_lum = 4.16–4.39` and damps pericellular `F` variation across the `ICM` (`f_icm_cv` drops from `0.036–0.104` in `hydraulics_only` to `0.028–0.067`) without altering `t_commit` (`15.0`) or `N/G` fate counts (`0` cell flips relative to `hydraulics_only`). Unlike Stage 4b's unseeded-sink inversion on already-split static endpoints, opening the luminal pool gradually from `f_cav = 1.5%` during `32 → 64` cleavage leaves fate proportions invariant.
- **Cavity centroid steering and reversed `-1%` seed check:**
  - `two_way_coupled` shifts the endpoint 3D cavity centroid by `0.513, 0.459, 0.177 R_env` relative to `hydraulics_only`, while `two_way_shuffled` also shifts it by `0.492, 0.442, 0.070 R_env` because any heterogeneous `ICM` tension perturbation redirects early pocket selection; true vs. shuffled coupling is separated specifically by `PrE` roof alignment (`63.5%` vs. `45.8%`, `3/3` histories).
  - Reversing the initial `-1%` contact-area seed at `t = 6.0` (before `t_seal = 7.0`) yields **identical** endpoint cavity positions and `pre_roof_share` (`51.82%, 62.70%, 75.98%`) to the `+1%` seed, because pre-seal paracellular drainage (`t ∈ [6.0, 7.0]`) erases the `±1%` starting radius contrast before net inflation opens—leaving post-seal contact-area pumping (`0.04 A_hat`) and `N/G` tension modulation to determine the winner.
- **Wall-pinned inward expansion residual (`e_hat`):** Mean expansion residual is `+0.117 R_env` (`hydraulics_only`) and `+0.156 R_env` (`two_way_coupled`): the lumen's outer edge moves outward (`+0.11` to `+0.28 R_env`) while its inner edge pushes inward (`−0.24` to `−0.59 R_env`) as the sub-mural cavity relaxes toward the embryo interior inside the spherical envelope, rather than remaining rigidly pinned to the outer wall.
- **Cohort sizing (`80%` power, two-sided `α = 0.05`):**

| Contrast | Mean paired diff | Between-history SD | Effect size `d_z` | Required `N` (`80%` power) |
|---|---:|---:|---:|---:|
| `two_way_coupled` vs. `hydraulics_only` (roof `PrE` share) | `+0.2124` | `0.1181` | `1.80` | **`5` histories** |
| `two_way_coupled` vs. `two_way_shuffled` (roof `PrE` share) | `+0.1768` | `0.1028` | `1.72` | **`5` histories** |
| `hydraulics_only` vs. `no_cavity` (`ICM` `G_high` share) | `+0.0278` | `0.0481` | `0.58` | **`26` histories** |

---

## 5. Representation and physical limits

1. **Conductance gap remains open:** As shown by `slit_conductance_null`, single-cavity coarsening depends on `G_CONDUIT_HYD = 120` rather than the resolved rigid-slit conductance (`2.15 × 10⁻⁶ × assumed`). Resolving whether dynamic contact opening and a shell pressure limit bridge that gap is deferred to the dedicated contact-opening study ([draft protocol](blastocyst_contact_opening_shell_protocol_DRAFT.md)).
2. **Polyhedral Laguerre tissue bridge vs. free-surface phase field:** Tissue mechanics are modeled on CPU in the 3D moving-seed Laguerre/power-diagram foam inside a rigid 42-face spherical envelope (scaled isotropically by `(1 − f_cav)^(-1/3)`), not in a free-surface 3D phase-field PDE with deformable zona pellucida or explicit curved hydraulic slits.
3. **Feasibility sample size:** `N = 3` independent fresh-zygote histories (`h1308–h1310`) is a feasibility cohort; formal hypothesis testing on roof sorting requires expanding to `N ≥ 5` histories (and `N ≥ 26` for bulk `G_high` proportion shifts).
