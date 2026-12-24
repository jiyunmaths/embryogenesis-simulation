# Stage 5 frozen-parameter experimental predictions and held-out blastocyst validation

## Scope, blinding boundary, and prior-exposure disclosure

Section 5 of the [blastocyst test plan](blastocyst_test_plan.md) requires constraining the physical scale and intervention mapping from independent untreated and biomechanical data, freezing all model parameters and quantitative predictions **before** opening held-out evaluation records, comparing against side-blind geometry-only and label-permuted baselines, and explicitly distinguishing retrospective published benchmarks from independent held-out cohorts.

### Prior-exposure disclosure (recorded before execution)

1. **Known qualitative literature facts:** Prior to freezing this protocol, we knew from published summaries of [Dumortier et al., 2019](https://doi.org/10.1126/science.aaw7709) (and user discussion) that maternal *Myh9* (`mMyh9^{+/-}`) blastomeres have reduced actomyosin cortical tension and that in `mMyh9 / WT` chimeric mouse embryos the dominant blastocoel preferentially forms on the lower-contractility `mMyh9` side; from [Chan et al., 2019](https://www.nature.com/articles/s41586-019-1309-x) that mouse blastocoel hydrostatic pressure rises from `~650 Pa` (early) to `~1,500 Pa` (mature); and from [Schliffka et al., 2024](https://doi.org/10.1038/s41556-024-01501-z) that `Na+/K+`-ATPase (`Ouabain`) inhibition suppresses blastocoel inflation.
2. **Already-opened calibration files (used here for calibration/intervention bounds only):**
   - The four September 2020 `S-BIAD1193` full-volume light-sheet movies (`200907_e4`, `200909_e1`, `200909_e2`, `200909_e3`; `62` stacks) screened in [blastocyst_september_screen_assessment.md](blastocyst_september_screen_assessment.md).
   - Independent non-chimera biomechanical spreadsheets in `https://ressources.curie.fr/frackening/`: `Fig S6/Tension.xlsx` (`n = 25` `(+)`-blebbistatin controls vs. `n = 24` `(-)`-blebbistatin myosin-II-inhibited embryos, giving mean cortical-tension ratio `0.375`, median `0.301`) and `Fig S10/CellCurvature.xlsx` (`307` interface curvature rows).
   - File manifests (`embryo-sbiad1193-manifest.tsv`, `embryo-SBIAD1193-record.json`) and directory listings.
3. **Strictly unopened evaluation files prior to `locked_predictions.json`:**
   - **Tier A (Retrospective published chimera workbooks, Dumortier et al., 2019):** `https://ressources.curie.fr/frackening/Fig%204%20-%20S8/mMyh9Chimeras.xlsx` and `Fig%202%20-%20S8/mCdh1Chimeras.xlsx` — **unopened**.
   - **Tier B (Independent 2024 numerical source-data workbook, Schliffka et al., 2024):** `41556_2024_1501_MOESM21_ESM.xlsx` (`Nature Cell Biology` 2024 source data) — **unopened**.
   - **Tier C (Reserved held-out 3D light-sheet cohort, BioStudies `S-BIAD1193` November 2020 session):** All `64` first-burst OME-TIFF stacks across `201123_e1` (`16`), `201123_e2` (`16`), `201123_e4` (`18`), and `201123_e5` (`14`) — **unopened since project inception**.

A two-phase runner (`lock` then `score`) enforces this boundary in code: `lock` blocks access to all Tier A/B/C URLs and paths while generating `locked_predictions.json` with SHA-256 digests of the protocol, frozen solver, and calibration inputs; `score` refuses to run unless `locked_predictions.json` already exists and passes hash verification.

## 1. Frozen hydraulic model and independently constrained intervention range

All whole-embryo hydraulic coefficients remain **frozen** at the Stage 4a values in [`benchmarks/blastocyst_power_network.py`](../benchmarks/blastocyst_power_network.py) (`V_* = 4π/3`, `u_min = 0.01`, `u_core = 0.10`, `J_PUMP = 0.015`, `G_PORT = 320π`, `G_PJ = 450π`, `HORIZON = 36.0`, `BDF` coarse `1e-6/1e-8` and fine `1e-8/1e-10`), evaluated across all seven archived 64-cell developmental geometries (`histories 1301–1307`, reconstructed via `< 180 MB` cell-by-cell `.npz` streaming).

- **Physical pressure/time anchor (untreated controls):** In untreated `200909_e1` and `200909_e2`, enclosed blastocoel growth spans `3.0–4.5 h` (`1–2 pL → 37–63 pL`), while early-to-mature mouse blastocoel pressure spans `~650–1,500 Pa` ([Chan et al., 2019](https://www.nature.com/articles/s41586-019-1309-x)), mapping `36` dimensionless hydraulic units to `~4 h` of coarsening/expansion (`1` model unit `≈ 6.7 min`) and dimensionless pressure `p_p ~ 1` (`γ_0 = 2`) to the `~10²–10³ Pa` Laplace pressure scale of intercellular pockets (`R ~ 5–15 µm`, `γ_cortex ~ 0.5–1.5 nN/µm`).
- **Mechanically justified `mMyh9` cortical-tension multiplier `α_γ = γ_mMyh9 / γ_WT`:** Independent micropipette aspiration under pharmacological myosin-II inhibition (`Fig S6/Tension.xlsx`) gives `γ_(-) / γ_(+) = 0.375` (`95%` bootstrap CI `[0.254, 0.509]`). Because maternal `Myh9` deletion (`mMyh9^{+/-}`) preserves `Myh10` and zygotic paternal `Myh9`, its tension reduction is bounded below by saturating myosin-II inhibition (`0.38`) and above by mild reduction (`0.70`). Freeze the **primary point intervention `α_γ = 0.55`** (`−45%` cortical tension on `mMyh9` cells; contact Laplace modulus `γ_p = γ_i + γ_j`) alongside the **full sensitivity interval `α_γ ∈ {0.38, 0.55, 0.70}`** (`−62%`, `−45%`, `−30%`).

## 2. Predeclared quantitative predictions and matched controls (`lock` phase)

### A. Unilateral 50:50 clonal contractility chimeras (Tier A retrospective + Tier B check)

Partition each 64-cell embryo (`h1301–h1307`) into its two exact 32-cell first-cleavage founder lineages (`addresses.npy` bit `0`: `'0'` vs. `'1'`). For each history, run **both** unilateral assignments (`founder '0' = mMyh9, '1' = WT` and swapped `'1' = mMyh9, '0' = WT`; `14` paired orientations nested within `7` independent embryos) under unbiased `+1%` and `−1%` contact-area initial perturbations (`28` perturbed runs per `α_γ`), plus:

1. **Side-blind geometry-only control (`WT / WT`, `α_γ = 1.0`):** Identical solver and area perturbations with uniform contractility, scored against the same founder half labels.
2. **Label-permuted null (`10,000` draws):** Random balanced founder-side sign flips across the `7` histories (`exact binomial / sign null = 0.50`).

Define the **altered-half (`mMyh9`-half) outcome** on each run at `t = 36` by two predeclared metrics: (i) **hemisphere projection** `(x_cav − x_0) · (x̄_mMyh9 − x̄_WT) > 0` (`1` if the volume-weighted lumen centroid lies on the `mMyh9` side of the tissue center, `0` otherwise; primary binary score `p_mMyh9_half`), and (ii) **winning-pocket clonal composition** (`mMyh9–mMyh9` = `1`, `mMyh9–WT` interface = `0.5`, `WT–WT` = `0`). Average nested orientations/signs within each history first so the **embryo (`n = 7`)** is the unit of uncertainty (cluster bootstrap `95%` CI).

### B. 8-cell single-blastomere graft chimeras & Ouabain pump inhibition (Tier B, Schliffka et al., 2024)

1. **8-cell `WT` graft on `mMyh9` host (`mMyh9_host + WT_graft` vs. `WT_host + WT_graft` sham):** Using exact 3-bit 8-cell-stage clones (`addr[:3] ∈ {'000'..'111'}`, `8` cells per clone), assign `1` clone as `WT` graft (`γ_i = 1.0`) and `7` clones as `mMyh9` host (`γ_i = α_γ`, `56` graft placements nested in `7` embryos) vs. `WT_host + WT_graft` (`α_γ = 1.0`). Bisect each embryo at `x_0` perpendicular to `x̄_graft − x_0` into equal **graft-distal** vs. **graft-proximal** halves (matching the equatorial bisection definition in `S-BIAD1193` metadata) and predict the fraction of embryos whose lumen centroid forms in the **graft-distal (`mMyh9`-pure) half**.
2. **Ouabain osmotic-pump inhibition (`J_PUMP` reduction vs. `DMSO` control):** On `h1301–h1307`, run `J_PUMP = 0.0` (`1 mM` complete `Na+/K+`-ATPase blockade) and `J_PUMP = 0.00375` (`75%` pump reduction for `500 µM` partial blockade) vs. intact `J_PUMP = 0.015`, both sealed and with weak physiological tight-junction paracellular turnover (`l_v = 0.02`), locking predicted relative lumen volume retention `V_tot(36)_treated / V_tot(36)_control`.

### C. Held-out 3D light-sheet cohort (`S-BIAD1193` November session `201123_e1, e2, e4, e5`, Tier C)

Apply the **exact unchanged automated 3D observation pipeline** frozen in [blastocyst_september_screen_protocol.md](blastocyst_september_screen_protocol.md) (`4 × 4` block average, lateral-margin row baseline subtraction, `1.2`-block Gaussian filter, `z = 0 / z = 40` bright-cortex QC, 26-connected dark-core threshold `τ = 1.8` with `τ ∈ {1.5, 2.1}` sensitivity, minimum pocket `250 µm³`). Lock four quantitative held-out predictions derived from the September calibration + Stage 4a/4b model:

1. **Single-cavity dominance (`≥ 80%` share):** Among all bursts resolving an enclosed cavity `≥ 2,000 µm³` at `τ = 1.8`, the largest enclosed cavity holds `≥ 80%` of total enclosed lumen volume in **`≥ 90%` of bursts** (model: `98.99%` share in `6/7` histories; September: `100%`).
2. **Peripheral onset eccentricity:** Every embryo resolving cavitation onset (`first enclosed burst ≥ 1,000 µm³` without `z`-clipping loss of the pocket) begins off-center with 3D eccentricity **`ecc_onset ∈ [0.40, 0.90]`** (September `e1, e2`: `0.769, 0.746`; Stage 4b onset range: `0.48–0.75` on peripheral/sub-peripheral seeds).
3. **Inward eccentricity migration during expansion:** In every embryo whose enclosed blastocoel grows past `15,000 µm³` (`15 pL`) across `≥ 3` enclosed bursts, 3D eccentricity decreases from onset to peak volume (**`ecc_peak − ecc_onset ≤ −0.10`**, with `ecc_peak ∈ [0.15, 0.55]`; Stage 4b mean shift: `−0.214` one-way, `−0.253` two-way; September `e1, e2`: `−0.477`, `−0.353`).
4. **Carry non-cavitating / truncated embryos in the denominator:** Report all `4 / 4` November embryos (`no post-hoc exclusion`); classify right-censored pre-cavitation embryos (`< 2,000 µm³` throughout) and `z`-boundary-clipped bursts explicitly using the frozen September QC flags.

## 3. Missing-data rule and scoring gates (`score` phase)

1. **Missing-data and schema audit rule:** When `mMyh9Chimeras.xlsx` (Tier A) and `MOESM21_ESM.xlsx` (Tier B) are opened in `score`, inventory every worksheet and column header verbatim. Score every table that provides embryo-level lumen-side assignments (`mMyh9 / WT` chimeras) or embryo-level blastocoel volumes under `Ouabain / DMSO`. If a public workbook lacks embryo-linked lumen-side labels (for example, if it tabulates only pooled summary counts or inverse-bleb counts rather than blastocoel location), record that exact limitation in `score.json` without manual guessing or post-hoc re-definition.
2. **Quantitative agreement criteria:**
   - **Chimera steering:** Model passes on a chimera dataset if (i) predicted `p_mMyh9_half` at `α_γ = 0.55` falls within the observed `95%` Wilson/Clopper–Pearson binomial confidence interval (or within `±0.15` absolute equivalence margin), AND (ii) the frozen hydraulic model achieves strictly smaller absolute error `|p_pred − p_obs|` than the side-blind geometry-only (`WT/WT`) baseline (`0.50` on 50:50 chimeras).
   - **November `S-BIAD1193` 3D holdout:** Record exact pass/fail counts on each of the four locked criteria (`dominance share`, `ecc_onset`, `ecc_peak − ecc_onset`, and `100%` `4/4` denominator accounting with `0` corrupted stacks).
   - **Numerical & provenance checks:** Require `100%` pass on `BDF` coarse/fine water conservation (`< 10⁻⁷`), `locked_predictions.json` SHA-256 immutability before `score`, and `< 500 MB` peak RSS throughout.
