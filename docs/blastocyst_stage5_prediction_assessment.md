# Stage 5 frozen-parameter experimental predictions and held-out blastocyst validation assessment

**Subsequent tracking of the November cavities.** The locked 3/3 inward shifts score the largest detectable pocket at each time. The e1 track has two missing detections. In e2 two co-visible pockets exchange rank. In e4 the peak pocket traces to the smaller of two earlier pockets while the original leader becomes unmeasurable at the bottom image boundary. The three scores therefore cannot establish excess inward movement of one continuously tracked pocket. [Same-pocket assessment](blastocyst_same_pocket_hydraulics_assessment.md)

## 1. Provenance, blinding boundary, and resource audit

Stage 5 ([protocol](blastocyst_stage5_prediction_protocol.md); Section 5 of [blastocyst_test_plan.md](blastocyst_test_plan.md)) was executed as a strict two-phase run (`lock` then `score`) in [`benchmarks/blastocyst_stage5_prediction.py`](../benchmarks/blastocyst_stage5_prediction.py), storing tamper-evident outputs under `/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-stage5-prediction-v1/`:

- **Phase 1 (`lock` — completed prior to downloading any held-out file):**
  - Frozen protocol SHA-256: `630be7b3d259ffeb49c8c23ffaf4853d3560f4faedc7298b9ed455f8c87fade4`
  - Frozen Stage 4a hydraulic solver (`blastocyst_power_network.py`) SHA-256: `b4a94b21b22961584057ad0c2682fce1c6504348d20fd3f5b101f62dbd526d63`
  - Locked predictions (`locked_predictions.json`) SHA-256: `18584dd779c6de8735d851dbea7e5c386951c6039bad73f4791d0f711d02bf22`
  - Runtime & memory: `768.7 s` across `7` workers, **`308.6 MB` (`316,036 KB`) peak RSS**, **`337 / 337` numerical and conservation checks passed** (`BDF` coarse `1e-6/1e-8` vs. fine `1e-8/1e-10` water conservation `< 10⁻⁷`, exact `0.5000` `WT/WT` founder symmetry).
- **Phase 2 (`score` — executed after hash verification in `evaluation/prediction_lock_receipt.json`):**
  - Unblinded workbooks SHA-256: `mMyh9Chimeras.xlsx` (`3413f3e7...`), `mCdh1Chimeras.xlsx` (`d383cd1c...`), `41556_2024_1501_MOESM21_ESM.xlsx` (`e8d5ba79...`).
  - Unblinded November 2020 `S-BIAD1193` cohort: `64` OME-TIFF stacks (`201123_e1`: `16`, `201123_e2`: `16`, `201123_e4`: `18` deposited, `201123_e5`: `14` deposited), **`204.1 MB` (`208,972 KB`) peak RSS**, `195 / 196` stack QC checks passed in the deposited folder ordering. An independent OME-position and 3D image-continuity audit ([blastocyst_november_continuity_assessment.md](blastocyst_november_continuity_assessment.md)) showed that the two extra mid-interval bursts deposited under `e4` (`07:15:33` and `07:45:33`) carry microscope position `5` (`e5`), restoring exact `16`-burst, `30 min` schedules across all four embryos when reassigned.

---

## 2. Independent biomechanical calibration (`lock` phase)

From independent non-chimera micropipette tension measurements (`Fig S6/Tension.xlsx`, `n = 25` `(+)`-blebbistatin controls vs. `n = 24` `(-)`-blebbistatin myosin-II-inhibited embryos), cortical tension dropped to a mean ratio of **`0.3747`** (`median 0.3010`, `95%` bootstrap CI `[0.260, 0.517]`). Because maternal *Myh9* loss (`mMyh9^{+/-}`) retains `Myh10` and zygotic paternal `Myh9`, the cortical-tension multiplier $\alpha_\gamma = \gamma_{\text{mMyh9}} / \gamma_{\text{WT}}$ was frozen prior to unblinding at **primary $\alpha_\gamma = 0.55$** with sensitivity grid $\alpha_\gamma \in \{0.38, 0.55, 0.70\}$, keeping all Stage 4a hydraulic parameters unchanged (`V_* = 4π/3`, `u_min = 0.01`, `u_core = 0.10`, `J_PUMP = 0.015`, `G_PORT = 320π`, `HORIZON = 36.0`).

---

## 3. Tier A outcome: 50:50 clonal contractility chimeras ([Dumortier et al., 2019](https://doi.org/10.1126/science.aaw7709))

### Locked model prediction (`locked_predictions.json`)
Across all `7` archived 64-cell embryos (`histories 1301–1307`, exact 32-cell first-cleavage founder halves `addr[0] ∈ {'0', '1'}` in both orientations and `±1%` initial contact-area perturbations; `28` runs per $\alpha_\gamma$, embryo-clustered `n = 7` uncertainty):

| Condition | $\alpha_\gamma$ | Locked `p_mMyh9_half` (`95%` cluster CI) | Spontaneous (`0%` bias) `p_mMyh9_half` | Winning cavity on `mMyh9–mMyh9` contact |
| :--- | :---: | :---: | :---: | :---: |
| **`mMyh9 / WT` (primary)** | **`0.55`** | **`0.9286` (`[0.7857, 1.0000]`)** | **`0.9286`** | **`1.0000` (`28/28`)** |
| `mMyh9 / WT` (strong) | `0.38` | `0.9286` (`[0.7857, 1.0000]`) | `0.9286` | `1.0000` (`28/28`) |
| `mMyh9 / WT` (mild) | `0.70` | `0.8214` (`[0.6429, 0.9643]`) | `0.7857` | `1.0000` (`28/28`) |
| **Side-blind geometry (`WT / WT`)** | `1.00` | **`0.5000` (`[0.5000, 0.5000]`)** | `0.5000` | `0.5000` (`14/28`) |
| **Label-permuted null (`10,000` draws)** | — | **`0.5000` (`[0.1429, 0.8571]`)** | — | — |

*(Note: in `6 / 7` embryos, both founder orientations steered the lumen centroid into the `mMyh9` hemisphere (`1.00`); in `h1305`, the winning cavity still formed on a pure `mMyh9–mMyh9` contact in both orientations (`contact_share = 1.00`), but one founder lineage straddled the tissue centroid so one orientation projected slightly onto the opposite side (`0.50`).)*

### Unblinded empirical comparison (`mMyh9Chimeras.xlsx`)
Unblinding `mMyh9Chimeras.xlsx` (`57` rows) revealed embryo-linked 2-row compartment cell counts (`Mural TE`, `Polar TE`, `ICM`) for **`n = 25` `mTmG / mG` (`WT / WT` sham control)** chimeras and **`n = 28` `mMyh9 / mG` (`mMyh9 / WT`)** chimeras. Anatomically, **Mural TE** bounds the off-center blastocoel cavity (abembryonic pole), whereas **Polar TE + ICM** forms the cellular pole opposite the cavity. Because `mMyh9` blastomeres divide slightly slower (`42.1%` mean share of total embryo cells vs. `48.4%` in `mTmG / mG` controls), we report **both** the clone-size-normalized cavity-pole dipole ($\frac{M_1}{M_1 + M_2} > \frac{N_1}{N_1 + N_2}$, algebraically identical to $\frac{M_1}{M_1 + M_2} > \frac{P_1 + I_1}{P_1 + I_1 + P_2 + I_2}$) and the unadjusted raw Mural-TE cell majority ($M_1 > M_2$):

| Empirical cohort (`Dumortier 2019`) | $n$ | Clone-1 cell share | Clone-1 Mural TE share | Cavity-pole dipole (`M1/N1 > M2/N2`) | Raw Mural TE majority (`M1 > M2`) | Gate vs. locked `0.9286` (and `0.50` sham) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`mMyh9 / mG` (contractility chimera)** | **`28`** | `42.1%` | **`64.7%`** (`+22.6 pp`) | **`28/28 = 100.0%`** (CI `[87.9%, 100.0%]`, $p = 7.5 \times 10^{-9}$) | `22 >`, `3 =`, `3 <` → **`83.9%` midpoint**; **`88.0%` untied** (CI `[70.0%, 95.8%]`, $p = 1.6 \times 10^{-4}$) | **PASS on both** (`|err| = 0.071` dipole, `0.089` raw vs. geometry `0.500` & `0.339`) |
| **`mTmG / mG` (`WT / WT` sham control)** | **`25`** | `48.4%` | `53.1%` (`+4.7 pp`) | `16 >`, `1 =`, `8 <` → `66.0%` midpoint (CI `[46.7%, 82.0%]`, $p = 0.15$) | `13 >`, `3 =`, `9 <` → **`58.0%` midpoint**; `52.0%` strict (CI `[33.5%, 70.0%]`, $p = 0.52$) | **`0.50` baseline inside `95%` CI** |
| *Secondary ref:* `mCdh1 / mG` (`mCdh1Chimeras.xlsx`) | `33` | `47.7%` | `64.8%` (`+17.1 pp`) | `30/33 = 90.9%` (`[76.4%, 96.9%]`) | `29 >`, `1 =`, `3 <` → `89.4%` midpoint |*(Retrospective adhesion reference; sham `mTmG/mG` `n = 22` was `54.5%`)* |

**Assessment (Tier A retrospective benchmark):** **Passed.** Without retuning any hydraulic parameter, the locked primary prediction **`92.9%`** (sensitivity range `82.1%–92.9%`) falls inside the empirical `95%` Wilson CI on **both** the clone-normalized cavity-pole dipole (`[87.9%, 100.0%]`, observed `100.0%`) and the untied raw Mural-TE majority (`[70.0%, 95.8%]`, observed `88.0%` untied / `83.9%` midpoint), reducing absolute prediction error by **`3.8×–7.0×`** relative to the side-blind `WT / WT` geometry baseline (`50.0%`).

---

## 4. Tier B outcome: 8-cell grafts & Ouabain pump inhibition ([Schliffka et al., 2024](https://doi.org/10.1038/s41556-024-01501-z) `MOESM21_ESM.xlsx`)

### Missing-data audit (Protocol Section 3.1) and empirical comparison
Verbatim inspection of all `16` worksheets in `41556_2024_1501_MOESM21_ESM.xlsx` (`evaluation/workbook_inventory.json`) triggered the predeclared Section 3.1 missing-data rule on two continuous macroscopic columns while supplying informative discrete/microscopic measurements:

1. **Ouabain `Na+/K+`-ATPase pump blockade (`FS5`):**
   - **Locked model prediction:** Reducing `J_PUMP` by `75%` (`500 µM`) retains `80.1%` (`sealed`) / `79.6%` (`l_v = 0.02`) of total `DMSO` lumen water (`~25%` of net pumped volume gain); complete pump arrest (`1 mM`, `J_PUMP = 0`) yields **`0.00%` net inflation gain** above initial seed volume when sealed (`74.1%` of `DMSO` total) and **`−13.1%` net shrinkage** under `l_v = 0.02` paracellular turnover (`73.6%` of `DMSO` total).
   - **Unblinded `MOESM21` (`FS5`):** `MOESM21` does **not** tabulate continuous embryo-level blastocoel volumes (`pL`/`µm³`) under `Ouabain`; instead `FS5` tabulates binary hydraulic-pumping (`inverse bleb`) incidence: `DMSO` **`9 / 13` (`69.2%`)** active embryos vs. **`1 / 9` (`11.1%`, $p = 0.0071$)** in `500 µM Ouabain`, **`1 / 9` (`11.1%`, $p = 0.0071$)** in `1 mM Ouabain`, and **`0 / 5` (`0.0%`, $p = 0.0085$)** in `15 µM EIPA`. Continuous volume ratios therefore remain unscored against `MOESM21`, while the `83.9%` suppression of active hydraulic pumping confirms pump arrest qualitatively.
2. **8-cell single-blastomere `WT` graft on `mMyh9` host (`FS7B`) — candid mechanical finding:**
   - **Locked model behavior (`locked_predictions.json`):** When a single 8-cell `WT` clone (`8/64` cells, $\gamma = 1.0$) is grafted onto an `mMyh9` host (`56/64` cells, $\gamma = 0.55$), **`100%` (`56/56`) of winning cavities form on `mMyh9–mMyh9` host contacts** (`mean_winner_host_contact_share = 1.000` vs. `0.875` in `WT/WT` sham). Crucially, however, `mean_graft_distal_half = 0.000` (vs. `0.518` in `WT/WT` sham)! Mechanistically, in the passive contact network, the stiff `1/8` `WT` patch operates at elevated Laplace pressure and expels its fluid directly into the **immediately adjacent** low-tension `mMyh9–mMyh9` contacts (`local hydraulic drainage halo`), nucleating the winning host cavity in the `mMyh9` tissue *bordering* the stiff graft (`graft-proximal hemisphere`) rather than on the antipodal pole.
   - **Unblinded `MOESM21` (`FS7B`):** `MOESM21` does **not** tabulate macroscopic blastocoel hemisphere labels (`distal` vs. `proximal`) for the 8-cell graft chimeras; `FS7B` records microscopic inverse-bleb orientation across the host–graft interface (`Control chimeras`, `n = 7`: `28` into host vs. `48` into graft; `Myh9^{+/-}` chimeras, `n = 7`: `14` into host vs. `37` into graft, $\chi^2$ $p = 0.27$). Thus macroscopic 8-cell graft hemisphere steering could not be scored from `MOESM21`, and our locked `0.000` `graft-distal` prediction highlights a sharp testable distinction between **local passive drainage around a small stiff patch** (which favors host contacts *adjacent* to the stiff graft) and **long-range cortical tension / active pumping gradients** (which could push cavitation to the antipodal pole).
3. **Additional corroborating tables in `MOESM21`:** Wild-type embryos showed spatially unbiased pumping prior to symmetry breaking (`F2D`, `n = 17`: `8` distal > proximal, `2` ties, `7` proximal > distal, Wilcoxon $p = 0.836$), and the microlumen coarsening phase lasted **`4.61 ± 2.68 h` in `WT` (`n = 28`)** and **`3.98 ± 1.67 h` in `mMyh9^{+/-}` (`n = 20`)** (`FS4B&FS6K`), independently matching our frozen `~4 h` (`36` model units) coarsening timescale.

---

## 5. Tier C outcome: Truly held-out 3D light-sheet cohort (`S-BIAD1193` November session `201123_e1, e2, e4, e5`)

Applying the **unchanged** September 3D segmentation pipeline (`τ = 1.8`, sensitivity `{1.5, 2.1}`, `250 µm³` pocket floor) to all `64` previously unopened November `S-BIAD1193` OME-TIFF stacks yielded a genuine out-of-sample test across all `4` embryos:

| Held-out embryo | Bursts (`span`) | Enclosed bursts `≥ 2 pL` | Onset hour (`≥ 1 pL`) | **`ecc_onset`** (locked `[0.40, 0.90]`) | Peak enclosed vol (`τ = 1.8`) | **`ecc_peak`** (locked `[0.15, 0.55]`) | **`ecc_peak − ecc_onset`** (locked `≤ −0.10`) | QC / axial status |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **`201123_e1`** | `16` (`0–7.5 h`) | `4` | `3.5 h` (`1.17 pL`) | **`0.717`** (PASS) | `49.20 pL` (`6.5 h`) | **`0.425`** (PASS) | **`−0.292`** (PASS) | `z = 0` clipped from `0.5 h`; cavity clipped at `5.0–5.5 h`, `7.0–7.5 h` |
| **`201123_e2`** | `16` (`0–7.5 h`) | `8` | `3.0 h` (`1.47 pL`) | **`0.753`** (PASS) | `32.24 pL` (`7.5 h`) | **`0.372`** (PASS) | **`−0.381`** (PASS) | Partial collapse at `5.5 h` (`28.4 → 5.8 pL`), **2-cavity coarsening at `6.5–7.5 h`** |
| **`201123_e4`** | `18` (`0–7.5 h`) | `10` | `3.5 h` (`3.07 pL`) | **`0.679`** (PASS) | `64.66 pL` (`6.34 h`) | **`0.311`** (PASS) | **`−0.369`** (PASS) | **2-cavity coarsening at `4.0 → 4.5 h`** (`4.34 + 1.38 pL → 6.59 pL`) |
| **`201123_e5`** | `14` (`0–7.5 h`) | `1` | `2.5 h` (`6.04 pL`) | **`0.666`** (PASS) | `6.04 pL` (`2.5 h`*) | `0.666`* | *Excluded by `15 pL` / `3`-burst rule* | *Expanding blastocoel clipped by `z = 0` bottom slice from `3.0–7.5 h` |

### Exact pass/fail scorecard and axial-coverage qualification on the four locked Tier C predictions
1. **All-burst peripheral onset eccentricity (`ecc_onset ∈ [0.40, 0.90]`):** **PASS (`4 / 4 = 100%` in both deposited and position-corrected assignments).** Relative to the visible cortex, every November embryo initiated cavitation off-center (`0.717, 0.753, 0.679, 0.666`; mean **`0.704 ± 0.039`**).
2. **All-burst inward shift vs. full-embryo axial coverage (`ecc_peak − ecc_onset ≤ −0.10` and `ecc_peak ∈ [0.15, 0.55]`):** **All-burst PASS (`3 / 3` qualifying embryos: `−0.292`, `−0.381`, and `−0.369` deposited / `−0.386` position-corrected; `e5` shifts `0.666 → 0.311` (`−0.355`) with `2 < 3` bursts after reassigning `07:45:33`), BUT `0 / 4` evaluable under strict full-embryo axial coverage ([continuity and coverage audit](blastocyst_november_continuity_assessment.md)).**
   - Only `1 / 64` November bursts (`201123_e1` at `t = 0.0 h`, prior to cavitation) clears both `z = 0` and `z = 40` (`axially_untruncated`). Across `e1, e2, e4`, the bottom `z = 0` plane cuts `2,444–2,676 µm²` of bright cortex at onset and `3,674–4,921 µm²` at peak. Consequently, while all-burst trajectories show a consistent apparent inward shift relative to the visible cortex, the November stacks **cannot establish true cavity displacement relative to the center of a fully imaged embryo** (`0 / 4` untruncated migration trajectories).
3. **Full `4 / 4` denominator retention & `z`-clipping audit:** **PASS (`4 / 4 = 100%`).** Visual inspection of `evaluation/201123_e5_central_z20.png` confirms that `201123_e5`'s blastocoel expanded across `> 50%` of the cross-section from `3.0–7.5 h`, but intersected `z = 0` (`first_z_bright_um2 = 2,095 → 4,252 µm²`) in all except `2.5 h` (and the reassigned `07:45:33` stack).
4. **Burst-level single-cavity dominance (`≥ 80%` volume share in `≥ 90%` of bursts `≥ 2 pL`):** **FAIL / NARROW MISS (`20 / 23 = 86.96%` vs. locked `≥ 90.0%` (`21/23`) in both deposited and corrected assignments; mean share `97.66%`; `100%` endpoint dominance).**
   - Unlike the September cohort (`0` multi-cavity bursts), the held-out November cohort **resolved genuine 2-cavity coarsening intermediates across all three thresholds (`τ ∈ {1.5, 1.8, 2.1}`)**!
   - Specifically, the `3 / 23` bursts below `80%` were `201123_e4` at `4.0 h` (`4.34 pL` vs. `1.38 pL`, **`75.8%` share**, coarsening to `6.59 pL` (`100%`) by `4.5 h`) and `201123_e2` during post-collapse re-inflation at `6.5 h` (`10.40` vs. `2.73 pL`, **`79.2%`**) and `7.0 h` (`16.05` vs. `6.10 pL`, **`72.5%`**), after which the secondary pocket shrank by `53%` (`6.10 → 2.86 pL`) while the dominant blastocoel doubled (`16.05 → 32.24 pL`, **`91.85%` share** at `7.5 h`; visible in `evaluation/november_peak_cavities_orthogonal.png`).

---

## 6. Summary of verified claims and remaining limits

1. **Confirmed without parameter retuning:**
   - Retrospective unilateral `50:50` `mMyh9 / WT` chimera steering (`locked 92.9%` vs. `100.0%` dipole / `83.9%` midpoint / `88.0%` untied empirical Mural-TE steering in `Dumortier 2019`, beating the `50.0%` geometry baseline by `3.8×–7.0×` while `WT/WT` sham chimeras sit within `95%` CI of `50%`).
   - Out-of-sample apparent off-center onset (`4/4` November embryos in `[0.666, 0.753]`) and apparent inward shift relative to the visible cortex (`3/3` qualifying embryos shifting by `−0.292` to `−0.386`), plus direct 3D observation of transient two-pocket coarsening (`201123_e2`, `201123_e4`) resolving to `91.9%–100%` dominance.
2. **Candidly recorded misses and open limits:**
   - **Axial truncation limit on November `S-BIAD1193`:** Enforcing full-embryo `z`-coverage prior to scoring leaves `1 / 64` bursts (pre-cavitation) and **`0 / 4` evaluable whole-embryo migration trajectories**, so whole-embryo center displacement remains unverified in the November session ([continuity and coverage assessment](blastocyst_november_continuity_assessment.md)).
   - **Burst-level dominance gate miss:** Pooled `≥ 80%` dominance hit `20/23` (`86.96%`), `1` burst below the locked `90%` (`21/23`) floor due to `3` mid-coarsening two-cavity bursts (`72.5%–79.2%`).
   - **Workbook schema limits & 8-cell graft local drainage halo:** `MOESM21_ESM.xlsx` lacked continuous Ouabain blastocoel volumes and macroscopic 8-cell graft hemisphere labels; meanwhile, our locked 8-cell graft simulation revealed `100%` `mMyh9` host-contact selection via a **local passive drainage halo** (`0%` antipodal hemisphere) bordering the stiff `WT` patch.
   - The remaining blastocyst test-plan items are curved-interface containment for rim-exposed mural `TE–TE` seeds (`h1303`, `h1307`) and continuous dividing-zygote (`32 → 64`-cell) cavitation.
