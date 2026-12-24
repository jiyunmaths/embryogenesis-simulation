# Critical Project Review: Stationary N/G Nullcline Theorem, Live Reporter Lineage Benchmarks (Kim-Yip et al. 2025), Published Tristable Circuit Comparator (De Mot et al. 2016), Confined Bidirectional Coupling, and 3D Free-Vertex Mechanics (9 November 2026)

**Date:** 9 November 2026 (18:10 EST)  
**Project:** `embryogenesis-simulation`  
**Scope:** Comprehensive audit of all 28 analytical, empirical, and numerical studies, 12 Git commits (`e7fc11a` through `c675555`), working-tree modules, and `data4` compute runs executed between **8 November 2026 (17:45 EST)** and **9 November 2026 (18:10 EST)**.

---

## 1. Executive Synthesis of the November 8–9 Advances

In the 24-hour window since our previous review on 8 November (17:50 EST), the `embryogenesis-simulation` project executed **28 tightly disciplined analytical, empirical, and numerical studies** across five interconnected fronts, while also resolving the repository-hygiene backlog with **12 structured Git commits** (`e7fc11a..c675555`).

Rather than hiding negative results or engaging in open-ended parameter sweeps, the work systematically answered the open questions from November 8 through exact mathematical proofs, lossless experimental data extraction, and explicit-interface mechanical formulations:

```mermaid
flowchart TD
    subgraph P1["1. Saiz 2016 Benchmark & Nullcline Theorem"]
        S1["Frozen Joint-Marker Rank Test\nModel rho = -1 vs. Exp -0.39 to -0.68\n7/7 Evaluable Arms Fail 0.20 Budget"] --> S2["119,070-Point Transient Grid & Diagnostics\n0/119,070 Joint-Feasible; 2/4 Litters Empty\nEven Under Independent Clocks/Widths"]
        S2 --> S3["Signal-Independent Nullcline Proof\nS_i = G_i(1+N_i^2) Eliminates Local Signal!\nAll Stationary Cells Lie on G*(N), rho = -1"]
    end

    subgraph P2["2. Kim-Yip 2025 Live Reporters & Optics"]
        L1["Python MCOS Graph Extraction (mat-io)\n9 Untreated NG Files; 30/60m Native Grid\n0.210 Normalization Shift Exposed"] --> L2["Raw Division Forecast & Controls (201 Events)\nConstant 7.29% vs Linear 18.26%; +9.24 pp\nExcess Division Penalty; Shared Offset Fails"]
        L2 --> L3["Shared-Embryo Optical Identifiability\n8 Diverse Cells Narrow 2-pt Forecast Width\nFrom 14.99% to 0.0106%; ICM Labels Needed"]
    end

    subgraph P3["3. Published Tristable Circuit (De Mot 2016)"]
        T1["Single-Cell Tristability & Ablation\n3 Stable Roots Verified; Still rho = -1!"] --> T2["Endogenous 2-Cell Formation & Withdrawal\nTiny Seed Decays; Bias Split Survives 99%\nRemoving Self-Activation Erases Split to 0"]
    end

    subgraph P4["4. Contact Physics & Confined Coupling"]
        C1["Contact Scorecard & Rupture Provenance\nOverlap -25% Half-Time / 45% Gap Leak\nS-BIAD1057 88 Pulls: Missing Pressure/Rp"] --> C2["Power-Partition Bridge & Spatial Ligand\nExact 0 Gap Flux; 32/32 Replays Pass\n36/36 Bidirectional Coupled Paths Pass"]
    end

    subgraph P5["5. Free 3D Vertex Mechanics"]
        V1["Free-Vertex Bonded Doublet QUALIFIED\nEnergy-Accounting Controller: 14.5% -> 0.056%\nArea Err 0.758%, Angle Err 0.0092°"] --> V2["Free Curved 4-Cell Complex (t=180)\nInterface Remeshing & Clock Separation Pass\nRim-Force, Late Speed & Clock Rounding Open"]
    end
```

### Primary Epistemic Verdicts

1. **Exact Mathematical Proof of Stationary N/G Rank Rigidity ([`docs/regulatory_constraint_assessment.md`](file:///home/sji/Documents/Programming/Python/embryogenesis-simulation/docs/regulatory_constraint_assessment.md)):**
   - Following the failure of the frozen rank test ($\rho = -1$ vs. experimental $-0.393$ to $-0.683$) and the $119,070$-candidate transient grid ([`TRANSIENT_FEASIBILITY_RESULTS.md`](file:///home/sji/Documents/Programming/Python/embryogenesis-simulation/benchmarks/stage_response/TRANSIENT_FEASIBILITY_RESULTS.md)), the project proved analytically that in the current intracellular circuit, setting $\dot N_i = \dot G_i = 0$ eliminates the local signal $S_i = G_i(1+N_i^2)$ entirely, confining all stationary cells to a single strictly decreasing curve $G_*(N)$ with $\rho(N,G) = -1$ **even when every cell receives a different spatial ligand concentration $S_i$**. This corrects our earlier hypothesis that spatial ligand heterogeneity alone could break stationary inverse ordering.
2. **Tristability Supports Cue-Free Memory via Self-Activation, Yet Retains Stationary Inverse Ordering ([`docs/published_circuit.md`](file:///home/sji/Documents/Programming/Python/embryogenesis-simulation/docs/published_circuit.md), [`docs/endogenous_pair.md`](file:///home/sji/Documents/Programming/Python/embryogenesis-simulation/docs/endogenous_pair.md), [`docs/endogenous_withdrawal.md`](file:///home/sji/Documents/Programming/Python/embryogenesis-simulation/docs/endogenous_withdrawal.md), [`docs/self_activation_maintenance.md`](file:///home/sji/Documents/Programming/Python/embryogenesis-simulation/docs/self_activation_maintenance.md)):**
   - In the 4-variable *De Mot et al. (2016)* circuit, intracellular self-activation enables a coexisting state and maintains $99\%$ of an opposing two-cell split after sensing-bias withdrawal—and removing self-activation erases that split to numerical zero ($5.4 \times 10^{-20}$). However, eliminating ERK from the stationary equations proves that all three stable roots remain strictly inversely ordered ($\rho = -1$), and the symmetric coexpressing state is linearly stable against tiny ($10^{-6}$) receptor fluctuations under equal mean-pool sensing.
3. **Live Reporter Lineages (*Kim-Yip et al., 2025*) Extracted and Audited Without Future Leakage:**
   - Using `mat-io 1.0.2` in an isolated environment, all 9 untreated MATLAB MCOS lineage graphs were decoded losslessly ([`LIVE_REPORTER_PYTHON_READER_RESULTS.md`](file:///home/sji/Documents/Programming/Python/embryogenesis-simulation/benchmarks/stage_response/LIVE_REPORTER_PYTHON_READER_RESULTS.md)). Across 201 divisions in 4 development embryos, constant continuation beats linear predivision extrapolation ($7.29\%$ vs. $18.26\%$ MAE), nondividing controls isolate a $+9.24$ percentage point excess linear error across division, and LOEO cross-validation proves that a shared postdivision offset fails to generalize ([`DIVISION_ADJUSTMENT_LOEO_RESULTS.md`](file:///home/sji/Documents/Programming/Python/embryogenesis-simulation/benchmarks/stage_response/DIVISION_ADJUSTMENT_LOEO_RESULTS.md)). Synthetic identifiability proves that shared embryo-level optical calibration across 8 diverse trajectories narrows 2-point near-exact forecast ambiguity from $14.99\%$ to $0.01056\%$ ([`SHARED_OPTICS_IDENTIFIABILITY_RESULTS.md`](file:///home/sji/Documents/Programming/Python/embryogenesis-simulation/benchmarks/stage_response/SHARED_OPTICS_IDENTIFIABILITY_RESULTS.md)), while preforecast ICM membership requires external frame-level annotations ([`PREFORECAST_ICM_ELIGIBILITY_RESULTS.md`](file:///home/sji/Documents/Programming/Python/embryogenesis-simulation/benchmarks/stage_response/PREFORECAST_ICM_ELIGIBILITY_RESULTS.md)).
4. **Explicit Surface & Power-Partition Mechanics Bypass the Diffuse Contact-Area Blocker ([`docs/mechanics_integration.md`](file:///home/sji/Documents/Programming/Python/embryogenesis-simulation/docs/mechanics_integration.md)):**
   - After [`docs/mechanics_contact_scorecard.md`](file:///home/sji/Documents/Programming/Python/embryogenesis-simulation/docs/mechanics_contact_scorecard.md) proved that diffuse overlap shortens touching exchange half-time by $25.08\%$ and loses $45.04\%$ contrast across a $1\epsilon$ gap, the project pivoted to **explicit shared-interface representations**.
   - Four major numerical gates passed independent saved-data audits:
     1. **Free-coordinate 3D bonded doublet (`free-vertex-mechanics-qualification-budgeted-v2`):** 6/6 paths pass to $t=180$; an energy-accounting step controller cut whole-run dissipation defect from $14.49\%$ to $0.0558\%$, achieving $0.758\%$ contact-area error and $0.0092^\circ$ Young-angle error.
     2. **Force-driven 4-cell power-partition contact bridge (`force-driven-contact-transport-v1`):** Exact zero direct flux across all 14 separating-medium gap intervals during contact loss and reformation.
     3. **Full spatial ligand replay (`spatial-ligand-contact-replay-v1`):** 32/32 integrations pass.
     4. **Confined bidirectional mechanochemical coupling (`bidirectional-contact-coupling-clock-followup-v1`):** After fixing an upstream NumPy 2.4.0 `flatiter` memory leak ($145\,\text{MB} \to 815\,\text{B}$) and a sub-ULP observation-boundary step trap, all **36/36 coupled paths, 18/18 solver pairs, and 20/20 clock pairs pass**, resolving moving-vs-fixed contact chemical responses ($0.02195 / 0.01885$).
5. **Free Curved 4-Cell Complex Reaches $t=180$ via Interface Remeshing; Spatial Force & Settling Blockers Isolated:**
   - Extending free 3D vertex mechanics to a 4-cell tetrahedral complex initially halted at $t=0.53\text{--}4.27$ due to triple-junction mesh crowding. Zero-time arclength triple-line redistribution plus shared-interface interior relaxation enabled all 6 paths to reach $t=180$ with all 44 map triplets passing representation budgets and actual step ratios $1.97\text{--}2.00$. However, qualification remains **false** because raw facet rim-force residuals, medium/fine late speeds, and non-monotonic angle errors persist unchanged under timestep refinement—isolating them as spatial/constitutive discrete-surface effects.

---

## 2. Pillar 1: Stage-Response Benchmark (`Saiz et al., 2016`) & The Nullcline Theorem

### 2.1 Frozen Joint-Marker Rank Test & Transient Grid Exhaustion

Following our November 8 recommendation to test rank-based within-embryo association, the project executed five sequential studies on the early calibration cohort (4 litters, 26 cultured endpoint embryos, 941 ICM rows; late evaluation outcomes kept strictly unopened):

| Study / Assessment | Scope & Grid | Key Quantitative Findings | Verdict |
| :--- | :--- | :--- | :--- |
| **1. Frozen Joint-Marker Ordering** ([`JOINT_MARKER_RESULTS.md`](file:///home/sji/Documents/Programming/Python/embryogenesis-simulation/benchmarks/stage_response/JOINT_MARKER_RESULTS.md)) | 18 frozen omitted-litter model endpoints vs. 26 early embryos | Model gives $\rho = -1.0$ across all 7 evaluable litter/arm pairs vs. experimental means **$-0.393$ to $-0.683$** (discrepancies $0.317\text{--}0.607 > 0.20$ budget). 8th pair (`032514_R4` treated) inconclusive due to near-tie shift ($-1 \to -0.911$). | **Inconclusive / 7 Qualified Mismatches** |
| **2. Joint Transient Feasibility** ([`TRANSIENT_FEASIBILITY_RESULTS.md`](file:///home/sji/Documents/Programming/Python/embryogenesis-simulation/benchmarks/stage_response/TRANSIENT_FEASIBILITY_RESULTS.md)) | $98 \text{ clocks} \times 135 \text{ receptions} \times 9 \text{ widths} = 119,070$ candidates ($\times 5$ fits) | **0 / 119,070 candidates** satisfy all fraction or rank gates (best full score $1.7845 > 1.0$). Omitted-litter effect MAE improves to **$11.62$ pp** (vs. $13.78$ pp duration baseline), but all 4 omitted joint gates fail. | **FAILED (No Joint-Feasible Point)** |
| **3. Saved-Trajectory Diagnostic** ([`TRANSIENT_DIAGNOSTIC_RESULTS.md`](file:///home/sji/Documents/Programming/Python/embryogenesis-simulation/benchmarks/stage_response/TRANSIENT_DIAGNOSTIC_RESULTS.md)) | Per-litter feasibility across 9 full-fit grids (1,170 samples) | Joint-feasible counts per litter: **`0, 14, 0, 198`** for `032514_R4`, `041114_R5`, `051514_R3`, `072814_R3P`. Even independent clocks/receptions/widths per litter cannot fit two of the four litters. | **Within-Litter Fraction/Rank Conflict** |
| **4. Slower-$G$ Intervention** ([`G_RESPONSE_INTERVENTION_RESULTS.md`](file:///home/sji/Documents/Programming/Python/embryogenesis-simulation/benchmarks/stage_response/G_RESPONSE_INTERVENTION_RESULTS.md)) | $\tau_G: 0.1 \to 1.0$ at fixed full-fit settings (54 integrations) | Improves $\rho$ error in $7/8$ litter/arm pairs (mean $\rho$ error $0.2097 \to 0.1574$), but degrades arm-fraction MAE (**$6.36 \to 43.57$ pp**) and effect MAE (**$12.72 \to 31.79$ pp**; joint score $1.7845 \to 8.1161$). | **FAILED (Severe Fraction Tradeoff)** |
| **5. Independent Constraint Audit** ([`CONSTRAINT_AUDIT_RESULTS.md`](file:///home/sji/Documents/Programming/Python/embryogenesis-simulation/benchmarks/stage_response/CONSTRAINT_AUDIT_RESULTS.md)) | Primary-source parameter & measurement-correction audit | Clarified $\tau_G=\tau_F=0.1$ are model assumptions (implying $80.06\,\text{h}$ $N$ and $8.01\,\text{h}$ $G/F$ half-times at fitted clock). Empirical depth correction shifts $\rho$ by $>0.05$ in $24/26$ endpoint embryos. | **Audit Complete; Late Data Closed** |

### 2.2 The Signal-Independent Stationary Nullcline Theorem

In [`docs/regulatory_constraint_assessment.md`](file:///home/sji/Documents/Programming/Python/embryogenesis-simulation/docs/regulatory_constraint_assessment.md) (commit `8c40970`), the project proved why spatial ligand heterogeneity cannot rescue the stationary $\rho(N,G) = -1$ rigidity of the current two-gene circuit:

$$\dot N_i = \frac{\alpha}{1 + (S_i G_i / K^2)^2} - N_i, \qquad \tau_G \dot G_i = \frac{S_i}{1 + N_i^2} - G_i.$$

At intracellular equilibrium ($\dot N_i = \dot G_i = 0$), the second equation yields $S_i = G_i(1 + N_i^2)$ for any positive cell-specific input $S_i > 0$. Substituting this into the first equation **eliminates $S_i$ identically**:

$$G_*(N) = \frac{K(\alpha/N - 1)^{1/4}}{\sqrt{1 + N^2}}, \qquad \frac{d\log G_*}{dN} = -\frac{\alpha}{4N(\alpha - N)} - \frac{N}{1 + N^2} < 0 \quad \forall N \in (0, \alpha).$$

> [!IMPORTANT]
> **Mathematical Consequence:** Regardless of how strongly extracellular ligand $F_i$, contact geometry, secretion, or uptake vary from cell to cell, every stationary cell in this circuit lies on the exact same one-dimensional monotonically decreasing curve $G_*(N)$. Checked across all 24 saved native full-ligand trajectories in histories `1201–1203` (where endpoint ligand concentrations span $3.99\text{--}4.97$ with log-SD $0.0381\text{--}0.0440$), every single endpoint has $\rho(N,G) = -1$ and lies within $2.33 \times 10^{-9}$ of $G_*(N)$.

---

## 3. Pillar 2: Live NANOG/GATA6 Reporter Lineages (*Kim-Yip et al., 2025*) & Optical Identifiability

To obtain direct temporal constraints on $(N, G)$ dynamics across cell divisions, the project acquired and audited the public live-imaging repository of *Kim-Yip et al. (2025)* (`4ffe2f269d264643dd4a3818dbb731c3343e6546`, 17 MAT files, $7.84\,\text{MB}$):

1. **Lossless Python Extraction of MATLAB MCOS Graphs ([`LIVE_REPORTER_PYTHON_READER_RESULTS.md`](file:///home/sji/Documents/Programming/Python/embryogenesis-simulation/benchmarks/stage_response/LIVE_REPORTER_PYTHON_READER_RESULTS.md)):**
   - Because standard `scipy.io.loadmat` cannot read opaque MATLAB MCOS `graph` objects, the team deployed pinned `mat-io 1.0.2` in an isolated virtual environment, extracting all 9 untreated files (7 embryo identifiers) with exact node tables and `Ir/Jc` CSC adjacency matrices (verified across 630 root-to-leaf paths).
   - **Critical Data-Hygiene Findings:**
     - Native reporter sampling is $30\,\text{min}$ (`NG-2/3/4`) or $60\,\text{min}$ (`NG-1/5/6/7`); the $15\,\text{min}$ nuclear frames are linearly interpolated and add zero independent reporter observations.
     - Full-recording min–max normalization shifts early GATA6 values by up to **$0.2098$ (`NG-1`) and $0.1420$ (`NG-2`)** because future maximum intensity leaks backward into early timepoints.
     - `NG-6` contains undocumented `Sox2` columns and was quarantined; `NG-2/4/5/7` were assigned to development ($201/250$ qualified divisions) and `NG-1/3` reserved for evaluation.

2. **Division-Aligned Forecasting & Nondividing Controls:**
   - **Predivision Baselines ([`DIVISION_FORECAST_BASELINES_RESULTS.md`](file:///home/sji/Documents/Programming/Python/embryogenesis-simulation/benchmarks/stage_response/DIVISION_FORECAST_BASELINES_RESULTS.md)):** Across the 201 eligible development divisions using raw unnormalized intensities, mother-median constant continuation beats unweighted predivision linear extrapolation in **all 4 embryos and all 3 channels** (joint N/G MAE **$7.29\%$ vs. $18.26\%$** of mother baseline; Hour 1: $7.16\%$ vs. $13.63\%$; Hour 2: $7.43\%$ vs. $22.88\%$).
   - **Matched Nondividing Controls ([`NONDIVIDING_FORECAST_CONTROL_RESULTS.md`](file:///home/sji/Documents/Programming/Python/embryogenesis-simulation/benchmarks/stage_response/NONDIVIDING_FORECAST_CONTROL_RESULTS.md)):** Across $4,655$ same-embryo, same-time, same-schedule uninterrupted 4-hour control pairs ($196/201$ divisions matched), joint constant/linear errors are **$4.92\% / 6.71\%$ in nondividing tracks vs. $7.31\% / 18.33\%$ across division**—demonstrating a **$+9.24$ percentage point excess linear extrapolation penalty across division** ($+11.30$ pp for NANOG, $+7.18$ pp for GATA6, positive in $4/4$ embryos).
   - **Failed Shared Postdivision Adjustment ([`DIVISION_ADJUSTMENT_LOEO_RESULTS.md`](file:///home/sji/Documents/Programming/Python/embryogenesis-simulation/benchmarks/stage_response/DIVISION_ADJUSTMENT_LOEO_RESULTS.md)):** Learning two relative postdivision offsets per reporter via leave-one-embryo-out (LOEO) cross-validation barely changed joint MAE ($7.2933\% \to 7.2535\%$), degraded `NG-2` ($+0.436$ pp) and `NG-7` ($+0.050$ pp), and worsened NANOG error ($8.318\% \to 8.497\%$). Constant continuation remains the unbeaten reference.

3. **Observation Operator, Shared-Optics Identifiability, and the Preforecast ICM Blocker:**
   - **Observation Contract ([`LIVE_OBSERVATION_CONTRACT_RESULTS.md`](file:///home/sji/Documents/Programming/Python/embryogenesis-simulation/benchmarks/stage_response/LIVE_OBSERVATION_CONTRACT_RESULTS.md)):** Formulated the nuclear mean intensity operator $I = b + g \cdot (\text{amount}/V_{\text{nuc}})$, showing why equal daughter partition of amount and nuclear volume preserves mean intensity without halving, and proving via synthetic counterexamples that identical initial $(N,G)$ fluorescence with hidden ligand $F=0.5$ vs. $F=4.0$ yields opposite initial $\dot G$ signs.
   - **Single-Trace vs. Shared-Embryo Optical Identifiability ([`SYNTHETIC_IDENTIFIABILITY_RESULTS.md`](file:///home/sji/Documents/Programming/Python/embryogenesis-simulation/benchmarks/stage_response/SYNTHETIC_IDENTIFIABILITY_RESULTS.md), [`SHARED_OPTICS_IDENTIFIABILITY_RESULTS.md`](file:///home/sji/Documents/Programming/Python/embryogenesis-simulation/benchmarks/stage_response/SHARED_OPTICS_IDENTIFIABILITY_RESULTS.md)):**
     - With unknown cell-specific affine optics, two hourly prepoints admit near-exact fits ($\le 10^{-6}$ pre-residual) whose 2-hour forecasts differ by **$25.94\%\text{--}34.68\%$** (and up to $52.70\%$ under a $1\%$ pre-residual budget).
     - Enforcing **shared embryo-level optical calibration** across 8 diverse synthetic cell trajectories collapses the near-exact 4-cell forecast envelope from **$14.99\%$ to $0.01056\%$** (whole 8-cell width **$0.01253\%$ shared vs. $41.85\%$ unshared**), although $>1\%$ forecast separation remains possible inside a $1\%$ observation-error tube.
   - **Preforecast ICM Eligibility Blocker ([`PREFORECAST_ICM_ELIGIBILITY_RESULTS.md`](file:///home/sji/Documents/Programming/Python/embryogenesis-simulation/benchmarks/stage_response/PREFORECAST_ICM_ELIGIBILITY_RESULTS.md), [`ICM_PUBLIC_DATA_SEARCH.md`](file:///home/sji/Documents/Programming/Python/embryogenesis-simulation/benchmarks/stage_response/ICM_PUBLIC_DATA_SEARCH.md)):** Source inspection proved that the repository's `ICM` lineage flag propagates *terminal* fate backward to ancestors, providing zero verified forecast-time compartment labels for the 201 dividing mothers. Rather than leaking future labels into initial cohort selection, the project froze a 201-mother annotation request packet (`icm-data-request.zip`) and paused empirical GRN fitting on this cohort until current-frame annotations are obtained.

---

## 4. Pillar 3: Published Tristable Circuit Comparator Line (*De Mot et al., 2016*)

In commits `37376f6`, `e49adaf`, `cdd8afb`, and `7b1037d`, the project implemented and audited the 4-variable $(G, N, R, E)$ intracellular network of *De Mot et al. (2016)* (`embryo/tristable.py`) across four tightly linked CPU studies:

| Study | Setup & Question | Key Results & Spectral Diagnostics | Scientific Conclusion |
| :--- | :--- | :--- | :--- |
| **1. Single-Cell Tristability** ([`docs/published_circuit.md`](file:///home/sji/Documents/Programming/Python/embryogenesis-simulation/docs/published_circuit.md)) | Fixed $F_p = 0.06$, 3 basin probes $\times$ published vs. autoactivation-ablated ($24$ runs) | Published arm has **3 stable roots**: $(G,N) = (1.887, 0.124)$, $(1.096, 1.405)$, $(0.003, 1.844)$. Ablated arm collapses to **1 root** $(0.089, 0.791)$. All 3 published roots still lie on an inversely ordered locus ($\rho = -1$). | Reproduces tristability & autoactivation requirement, but **does not break stationary inverse N/G ordering**. |
| **2. Endogenous 2-Cell Formation** ([`docs/endogenous_pair.md`](file:///home/sji/Documents/Programming/Python/embryogenesis-simulation/docs/endogenous_pair.md)) | Two cells coupled via mean evolving pool $\dot F = \frac{p(N_1)+p(N_2)}{2} - k_F F$ ($40$ runs) | Symmetric coexpressing root ($F=0.05855$) is **linearly stable** in both symmetric ($-0.0933$) and antisymmetric ($-0.0895$) modes! A $10^{-6}$ receptor difference decays to $4.55 \times 10^{-10}$. Maintained $3\%$ sensing bias ($\gamma = \pm 0.03$) drives large opposing split ($d_G = 0.899, d_N = 0.952$). | Mean-pool coupling does not spontaneously break symmetry from tiny seeds; **amplifies imposed sensing bias**. |
| **3. Sensing-Bias Withdrawal** ([`docs/endogenous_withdrawal.md`](file:///home/sji/Documents/Programming/Python/embryogenesis-simulation/docs/endogenous_withdrawal.md)) | Equalize sensing ($\gamma \to 0$) at $t=100$ after bias-driven split ($32$ runs, 3,039 audit checks) | Retains **98.99% of $d_G$ ($0.8903$) and 99.48% of $d_N$ ($0.9468$)** through $t=200$, converging to a verified unforced split equilibrium ($F=0.06586, \lambda_{\max} = -0.0864$) coexisting with the uniform root. | Demonstrates **bistable coexistence of uniform and split states** at identical parameters ($\gamma = 0$). |
| **4. Self-Activation Maintenance** ([`docs/self_activation_maintenance.md`](file:///home/sji/Documents/Programming/Python/embryogenesis-simulation/docs/self_activation_maintenance.md)) | Fork established cue-free split at $t=200$: intact vs. G/N autoactivation removed ($16$ runs) | Intact arm retains **99.99999%** of split ($d_G = 0.8903, d_N = 0.9468$); removing self-activation **erases the split to numerical zero** ($5.4 \times 10^{-20}$), relaxing to the uniform root ($F=0.00624$). | Proves intracellular self-activation terms are required to maintain the cue-established split in this model. |

---

## 5. Pillar 4: Contact Scorecard, Rupture Provenance, and Explicit Surface/Partition Bridges

### 5.1 Diffuse Contact Transport Failure & Conditional Inversion
- **Scorecard ([`docs/mechanics_contact_scorecard.md`](file:///home/sji/Documents/Programming/Python/embryogenesis-simulation/docs/mechanics_contact_scorecard.md)):** Reanalyzing 16 saved contact fixtures across 3 diffuse estimators (48 systems) proved that at $R=0.2, h=0.0105$, shell overlap shortens touching exchange half-time by **$25.08\%$** and causes **$45.04\%$ false contrast loss** across a $1\epsilon$ positive gap. The rim estimator fixes touching area but still leaks across gaps; the dominance estimator underestimates touching area.
- **Conditional Cylinder Inversion ([`docs/contact_reconstruction_assessment.md`](file:///home/sji/Documents/Programming/Python/embryogenesis-simulation/docs/contact_reconstruction_assessment.md)):** A 7-parameter product-logistic cylinder fit resolved $128/128$ noiseless cylinder fixtures (max touching-area error $8.00 \times 10^{-9}$, exact zero gap area) while rejecting $16/16$ curved controls as `UNRESOLVED`.

### 5.2 Physical Contact Inputs & Raw Mouse Doublet Rupture Audit (`S-BIAD1057`)
- In [`docs/contact_physics_assessment.md`](file:///home/sji/Documents/Programming/Python/embryogenesis-simulation/docs/contact_physics_assessment.md), the project audited all 7 *Firmin et al. (2024)* workbooks (reproducing $\alpha = 0.33888$, dimensional tension contrast $2.034\,\text{nN}/\mu\text{m}$, and ML7/EDTA washout recovery angles) alongside 88 destructive mouse doublet separation records from *de Plater / Firmin / Maître* (`S-BIAD1057`).
- On the 88 mouse rupture endpoints, a 1-parameter linear contact-radius model beat both constant and contact-area models in omitted-group CV (MAE **$15.43\,\text{nN}$** vs. $21.57\,\text{nN}$ constant and $18.63\,\text{nN}$ area; slope $5.013\,\text{nN}/\mu\text{m}$).
- A bounded HTTP range fetch of all 88 deposited TIFF files ($5.51\,\text{MB}$) decoded all 84 nonempty first-page ImageJ/OME headers, confirming that **sample-linked holding/separation pressure brackets, pipette radii $R_p$, and parent-embryo crosswalks are absent from public metadata** ([`docs/contact_physics_data_request.md`](file:///home/sji/Documents/Programming/Python/embryogenesis-simulation/docs/contact_physics_data_request.md)).

### 5.3 Explicit Partition Tracking, Power-Partition Bridge, and Confined 4-Cell Bidirectional Coupling

Rather than fitting more diffuse overlap cutoffs, the project built a progressive sequence of **explicit shared-interface models**:

1. **Closed-Box Contact Tracking ([`docs/contact_tracking.md`](file:///home/sji/Documents/Programming/Python/embryogenesis-simulation/docs/contact_tracking.md)):** 4 moving rectangular cells + explicit medium slab passed all 9 paths and 49,108 independent checks ($1.55 \times 10^{-15}$ amount conservation, exact zero cross-row flux across medium gaps).
2. **Force-Driven Spherical-Cap Doublet ([`docs/cap_doublet.md`](file:///home/sji/Documents/Programming/Python/embryogenesis-simulation/docs/cap_doublet.md)):** 12 paths and 33,612 internal states passed; doubling free-surface tension increases equilibrium contact area by $64.77\%$.
3. **3D Volume-Constrained Power Partition (`force-driven-contact-transport-v1` in [`docs/mechanics_integration.md`](file:///home/sji/Documents/Programming/Python/embryogenesis-simulation/docs/mechanics_integration.md)):**
   - 4 noncoplanar cells + 1 explicit medium compartment in $[-1,1]^3$ with Laguerre volume constraints ($\max$ relative volume error $1.51 \times 10^{-10}$, face-area error $/ L^2 \le 3.33 \times 10^{-16}$).
   - Contact $(1,3)$ detaches in $[0.034375, 0.0375]$ and reforms in $[0.178125, 0.18125]$ with **exact zero direct transfer across all 14 complete gap intervals** and $1.946\%$ finest dissipation defect.
4. **Full Spatial Ligand Replay (`spatial-ligand-contact-replay-v1`) & Bidirectional Coupling (`bidirectional-contact-coupling-clock-followup-v1`):**
   - Coupled the 4-cell power partition with full 5-compartment spatial FGF transport and the 4-variable *De Mot (2016)* intracellular circuit, plus $N$-dependent surface/contact tension ($\sigma_{im}, \sigma_{ij}$) and apical exposure polarity ($\mathbf p_i$).
   - **Engineering Breakthroughs:**
     - Isolated and eliminated a severe **NumPy 2.4.0 `flatiter` memory leak** in `eye`/`diag`/`fill_diagonal` (upstream NumPy `#30508`/`#30618`), cutting retained memory across 1,000 geometry evaluations from **$145.0\,\text{MB}$ to $815\,\text{bytes}$** and capping worker RSS at $92.8\text{--}117.4\,\text{MiB}$.
     - Repaired a sub-ULP mechanical observation-boundary step trap ($4.16 \times 10^{-17}$ remainder at $t=0.125$) via a 4-`nextafter` full-request boundary hint.
   - **Scientific Results (36/36 Coupled Paths, 18/18 Solver Pairs, 20/20 Clock Pairs Passed):**
     - Moving vs. fixed chemical contacts produce resolved marker responses of **$0.02195$ (formation) and $0.01885$ (maintenance)**, exceeding both the $0.01$ floor and $5\times$ clock uncertainty ($5.6 \times 10^{-5}$).
     - Incremental material tension/adhesion and polarity effects on chemistry remain below the $0.01$ floor ($0.0014\text{--}0.0035$), while modifying mechanical shared areas by up to $6.45\%\text{--}8.35\%$.

---

## 6. Pillar 5: Free 3D Vertex Mechanics — Doublet Qualification & 4-Cell Complex Diagnostics

### 6.1 Free-Vertex Bonded Doublet (`free-vertex-mechanics-qualification-budgeted-v2`)
- **Initial Pilot & Shape-Readout Discovery ([`docs/vertex_doublet.md`](file:///home/sji/Documents/Programming/Python/embryogenesis-simulation/docs/vertex_doublet.md)):** Evolving all 3D vertex coordinates of a triangulated doublet revealed that an equal-weight vertex covariance ratio ($1.0841$) falsely flagged round rims as elliptical because vertices bunched tangentially; the exact polygon arc-length second-moment ratio was **$1.0029$** and invariant to $1.78 \times 10^{-15}$ under collinear edge subdivision ([`docs/vertex_relaxation_diagnostics.md`](file:///home/sji/Documents/Programming/Python/embryogenesis-simulation/docs/vertex_relaxation_diagnostics.md)).
- **Energy-Accounting Timestep Controller ([`docs/mechanics_integration.md`](file:///home/sji/Documents/Programming/Python/embryogenesis-simulation/docs/mechanics_integration.md)):** Enforcing $|L_k - Q_k| \le 0.01\max(|L_k|,|Q_k|) + 128\epsilon_{\text{mach}}\max(1,|E|)$ per step reduced the finest-mesh whole-run dissipation defect from **$14.4865\%$ to $0.0558\%$** (worst path $0.0824\%$).
- **Qualification Verdict:** **PASSED (6/6 paths to $t=180$, 1,086 saved mesh-time intersection checks).** Across meshes $(6,24) \to (9,36) \to (12,48)$, contact-area error vs. continuum Young balance drops **$3.172\% \to 1.393\% \to 0.758\%$** and fitted Young-angle error drops **$0.3724^\circ \to 0.0794^\circ \to 0.0092^\circ$**. Compiled scalar triangle kernels provide a $6.09\times\text{--}8.73\times$ CPU speedup.

### 6.2 Free Curved 4-Cell Complex (6 Shared Interfaces, 4 Triple Lines, 1 Central Junction)

Removing the confining box of the power partition, the project constructed a free 3D 4-cell surface-mesh complex (`embryo/vertex_complex.py`, `embryo/vertex_mesh.py`) and executed a five-stage diagnostic sequence on `data4`:

| Stage / Run Folder | Innovation Tested | Outcome & Diagnostic Findings | Qualification |
| :--- | :--- | :--- | :--- |
| **1. Unmaintained Free 4-Cell** (`free-four-cell-mechanics-qualification-v1`) | Pure area-gradient descent + 4-volume Newton correction | All 6 paths stop early ($t = 4.27, 1.10, 0.53$) on the $0.05$ triangle-quality guard as the inward-moving outer triple junction shrinks a neighboring edge to $4.75\%$ of its initial length. | **FAILED (Mesh Crowding)** |
| **2. Triple-Line Redistribution** (`free-four-cell-mesh-qualification-v1`) | Zero-time $25\%$ arclength redistribution along triple polylines | Applies 2 maps per path, then stops at $t = 12.66, 1.48, 0.60$ when shared-interface interior vertices crowd the moving rim. All 12 map triplets pass audits. | **FAILED (Interior Crowding)** |
| **3. Interface-Interior Extension** (`free-four-cell-interface-mesh-execution-followup-v1`) | Simultaneous 1-ring centroid relaxation projected onto old incident interface triangles | **All 6/6 paths reach $t=180$** (721 frames each)! All **44/44 map triplets pass** ($\max \text{surface RMS}/L = 1.01 \times 10^{-4}$, $|\delta E_{\text{mesh}}|/E \le 5.1 \times 10^{-7}$). Fails actual step ratio ($0.958$ on mesh 12), rim-force, and late speed gates. | **Completed $t=180$; Qualification FALSE** |
| **4. Short Clock-Separation Pilot** (`free-four-cell-clock-separation-pilot-v1`) | Hessian-informed smaller caps (`0.032/0.016`, `0.008/0.004`, `0.005/0.0025`) over $t=0\text{--}3$ and $170\text{--}172$ | **All 12 probes & 18 audits pass** in ~1 min. Actual mean-step ratios reach **$1.969\text{--}2.000$** ($\ge 1.5$); paired surface RMS $/ L \le 6.49 \times 10^{-5}$; zero BVH collision flags. | **Pilot PASSED** |
| **5. Full $t=180$ Clock Refinement** (`free-four-cell-full-clock-refinement-v1`) | Full $t=0\text{--}180$ recovery at the pilot-supported clocks (6 paths, 721 frames each) | Step ratios pass (**$2.000 / 1.969 / 1.987$**); all 44 maps & paired surfaces pass ($\le 6.49 \times 10^{-5}$). **Three blockers remain:** (a) Mesh 12 refined $\sum h_k - 180 = 1.28 \times 10^{-10} > 10^{-10}$ due to binary64 addition rounding; (b) 35 floating BVH collision flags (all proven by exact rational checks to be legal shared-vertex contacts); (c) Raw facet rim-force ($0.518, 0.339, 0.238$), medium/fine late speed ($2.44 \times 10^{-4}, 3.83 \times 10^{-4}$), and mesh 6$\to$9 angle trend ($0.00476 \to 0.00487\,\text{rad}$) still fail and change by $\le 2.05 \times 10^{-7}$ from parent clocks. | **Completed $t=180$; Qualification FALSE** |

> [!NOTE]
> **Active Numerical Remediation (Observed 9 Nov 18:05–18:10 EST):** New modules [`embryo/vertex_clock.py`](file:///home/sji/Documents/Programming/Python/embryogenesis-simulation/embryo/vertex_clock.py) (exact dyadic `Fraction` time accumulation without endpoint snapping) and [`embryo/vertex_intersection.py`](file:///home/sji/Documents/Programming/Python/embryogenesis-simulation/embryo/vertex_intersection.py) (exact integer/rational nonlocal triangle intersection predicate), paired with [`benchmarks/vertex_numerics_qualification.py`](file:///home/sji/Documents/Programming/Python/embryogenesis-simulation/benchmarks/vertex_numerics_qualification.py), have just been authored to eliminate Blockers (a) and (b) before addressing the spatial rim-force and tangential-settling mechanics in (c).

---

## 7. Updated Epistemic Scorecard Across Project Objectives

| Objective / Track | Status | Current Audited Evidence & Remaining Blockers |
| :--- | :---: | :--- |
| **1. Chemical Organization** | **REACHED (Conditionally)** | Qualified across $N=3$ fresh GM histories (`1101–1103`) and $N=3$ regulatory histories (`1201–1203`, including 32$\to$64 whole-wave division in `1202/1203`). In the new 4-cell power partition, moving contacts drive resolved chemical responses ($0.02195$). |
| **2. Cell Identity & Commitment** | **NOT REACHED** | Current 2-gene circuit has $\rho(N,G) = -1$ at all equilibria regardless of spatial ligand ([`regulatory_constraint_assessment.md`](file:///home/sji/Documents/Programming/Python/embryogenesis-simulation/docs/regulatory_constraint_assessment.md)) and fails the *Saiz 2016* joint fraction/rank benchmark ($0/119,070$ feasible). Published *De Mot 2016* tristable circuit supports cue-withdrawn split maintenance via self-activation, but its 3 stable roots are still inversely ordered ($\rho = -1$). |
| **3. Shape & Free 3D Mechanics** | **PARTIAL (Doublet Qualified; 4-Cell Open)** | Free-vertex 3D bonded doublet is **fully qualified** ($0.758\%$ area error, $0.0092^\circ$ angle error, $0.0558\%$ dissipation defect). Confined 4-cell power partition qualifies contact loss/reformation and bidirectional coupling (36/36 paths). Free curved 4-cell complex reaches $t=180$ with valid remeshing, but fails raw rim-force, late full-speed, and angle-monotonicity gates. |
| **4. External Empirical Benchmarks** | **ACTIVE & UNCORRUPTED** | *Saiz 2016* late evaluation litters ($N=21$ embryos) and *Kim-Yip 2025* reserved live-reporter embryos (`NG-1/3`) remain **strictly unopened**. Live-reporter division benchmark ($201$ events) and shared-optics identifiability are complete; ICM-specific forecasting awaits external forecast-frame annotations, and dynamic contact-rupture fitting awaits `S-BIAD1057` pressure/pipette metadata. |

---

## 8. Strategic Recommendations & Next Steps

1. **Complete the Exact-Clock & Exact-Intersection Qualification, Then Diagnose Discrete Rim Forces (`Pillar 5`):**
   - Finish qualifying [`embryo/vertex_clock.py`](file:///home/sji/Documents/Programming/Python/embryogenesis-simulation/embryo/vertex_clock.py) and [`embryo/vertex_intersection.py`](file:///home/sji/Documents/Programming/Python/embryogenesis-simulation/embryo/vertex_intersection.py) via [`benchmarks/vertex_numerics_qualification.py`](file:///home/sji/Documents/Programming/Python/embryogenesis-simulation/benchmarks/vertex_numerics_qualification.py) to close the $1.28 \times 10^{-10}$ binary64 sum drift and the 35 floating BVH false positives.
   - Because the $t=180$ clock refinement proved that the raw facet rim-force residual ($0.238\text{--}0.518$) and late velocity ($2.44\text{--}3.83 \times 10^{-4}$) change by $< 2.05 \times 10^{-7}$ when halving $\Delta t$, **do not run another smaller-timestep full recovery panel**. Instead, analyze the discrete force decomposition at the triple line (where piece-wise flat facets meet curved interfaces and tangential vertex drift persists) on the already saved $t=180$ endpoints.
2. **Resolve the Stationary $\rho(N,G) = -1$ Structural Bottleneck Before Re-fitting `Saiz 2016` (`Pillars 1 & 3`):**
   - Both the current 2-gene circuit and the deterministic *De Mot (2016)* 4-variable circuit enforce $\rho(N,G) = -1$ at stationary roots when cells share common kinetic parameters.
   - To match experimental within-embryo rank correlations ($\rho \in [-0.68, -0.39]$) jointly with lineage fractions, the model requires either **(a) cell-to-cell parameter/production capacity heterogeneity** (e.g., cell-cycle or volume/inheritance variability across cells, which shifts individual cells onto different nullclines) or **(b) an explicit measurement-noise / reporter-variance model** calibrated on independent controls. Test this algebraically on saved states before launching any new grid search.
3. **Keep Held-Out Empirical Cohorts Strictly Closed (`Pillars 1, 2 & 4`):**
   - Maintain the freeze on the 21 late *Saiz (2016)* embryos, the reserved `NG-1/3` *Kim-Yip (2025)* live-reporter embryos, and dynamic rupture law fitting until the respective upstream blockers (joint early calibration, forecast-time ICM annotations, and `S-BIAD1057` pressure/pipette records) are resolved.
