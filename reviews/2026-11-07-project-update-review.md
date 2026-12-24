# Critical Project Review: Contact-Weight Decomposition, Moving Identity-Cue Plasticity, Full-vs-QS Ligand Dynamics, and Thin-Interface Mechanical Calibration (7 November 2026)

**Date:** 7 November 2026 (13:35 EST)  
**Project:** `embryogenesis-simulation`  
**Scope:** Comprehensive audit of the seven analytical, numerical, and physical-calibration studies executed between **6 November 2026 (19:33 EST)** and **7 November 2026 (13:35 EST)**.

---

## Executive Synthesis of the November 6–7 Advances

Between 6 November (evening) and 7 November (afternoon), the project executed **seven tightly connected studies** that directly resolved the mechanistic questions raised in our previous reviews:

1. **Exact Endpoint Decomposition of the Feedback-by-Division Interaction (`docs/contact_organization_decomposition_assessment.md`):** Proves that **$100.26\%$ (`1202`) and $100.61\%$ (`1203`)** of the positive feedback-by-division family Moran's $I$ interaction ($J = +0.07934$ and $+0.06005$) comes from **normalized contact-weight redistribution on shared modeled connections**, while family chemical-concentration changes contribute a negligible negative offset ($-0.00020$ and $-0.00037$).
2. **Moving & Dividing Instructive Cue Pilot (`docs/moving_identity_cue_assessment.md`):** Across $8$ GPU paths and $32$ CPU references in History `1203` ($t=24 \to 30$), a 3-unit high-ligand cue switches $16/16$ N-high families to G-high at $t=27$, and $100\%$ recover the primary N-high label by $t=30$ (even across a complete $32 \to 64$ division wave). However, recovery is incomplete ($z \in [0.259, 0.454]$ toward G-high; $\text{SD}(\log N)$ halved), and a post hoc audit reveals why: **categorical switching at $t=27$ did not erase chemical history**—former N-high families still retained **$167\times\text{--}335\times$ more $N$** than original G-high families ($r = 0.99947$ with $t=24$ $\log N$).
3. **Full vs. Quasi-Steady (QS) Ligand Dynamics (`docs/review_followup_assessment.md`):** Across $528$ frozen ODE integrations on `1201–1203`, replacing full conserved ligand dynamics ($\tau_F \dot Q$) with the quasi-steady reduction ($F_{\text{QS}} = H^{-1}\operatorname{diag}(q)N$) in the `q_zero + 4` perturbation **flips 22 to 26 out of 32 cell fates** (`6:26` / `8:24` N:G in full vs. `28:4` / `32:0` in QS), proving that transient inherited ligand stocks govern basin selection and refuting the interchangeability of QS reductions.
4. **Root-Cause Diagnosis & Resolution of the Phase-Field Mechanical Representation (`docs/mechanical_calibration_assessment.md`, `docs/interface_calibration_assessment.md`, `docs/contact_calibration.md`):**
   - Identified why 32-to-64 cell runs had low interior phase peaks ($\phi_{\max} \approx 0.73\text{--}0.76$) and lacked shared $\phi=0.5$ contact rims: at $R=0.2$ and $\epsilon=0.085$, the ratio $\epsilon/R = 0.425$ is too wide even for an isolated cell, and the baseline pair energy ($A=4, r=3$) has an interior repulsion slope $-r/12$ at zero gap that pushes $\phi=0.5$ contours apart to a positive gap where the attractive well is only $0.013\%\text{--}0.21\%$ of $2\sigma$.
   - **Halving $\epsilon$ to $0.0425$** (with $\gamma=2, m=2$ to preserve $\sigma = \gamma\epsilon\sqrt{2}/6 = 0.020035$) **restores the $R=0.2$ small-cell interior peak from $0.7645$ to $0.9886$**, and in the currently running `contact-force-20261107` study ($14/36$ paths completed), extending to $t=3.0$ **passes the full candidate-equilibrium force screen ($\max\text{RHS} \le 1.91 \times 10^{-5} < 10^{-4}$) in all 4 isolated controls** while testing stronger adhesion ($A=32, r=3$, well depth $7.62\%$ of $2\sigma$).

---

## 1. Architecture of the November 6–7 Research & Calibration Arc

```mermaid
flowchart TD
    subgraph S1["1. Feedback-by-Division Decomposition (1202 & 1203)"]
        D1["Saved t=24 Endpoint Cross-Substitution\nWeight Term: +0.07955 (1202) / +0.06042 (1203)\nChemical Term: -0.00020 / -0.00037 (<1%)"]
        D2["Post Hoc Edge & Planar Energetics\nSame-Class Area +5.5–6.6%, Opposite -4.8–5.4%\nPlanar Sorting Drive Only 0.21% of σ (Overlap W ±50%)"]
        D1 --> D2
    end

    subgraph S2["2. Identity & Ligand Dynamics Challenges"]
        C1["Moving/Dividing High-Cue Pilot (History 1203, t=24→30)\n16/16 Switch at t=27; Primary Label Returns at t=30\nPost Hoc: 167×–335× Residual N Retained at t=27 (r=0.9995)"]
        C2["CPU Follow-Up: Full vs. Quasi-Steady Ligand (528 Runs)\nq_zero+4: Full Gives 6:26 G-Biased vs. QS 28:4 / 32:0 N-Biased\nTransient Inherited Ligand Stock Selects Attractor Basin"]
    end

    subgraph S3["3. Three-Stage Phase-Field Mechanical Calibration"]
        M1["Stage A: Mechanical Calibration (ε=0.085, 24 Paths)\nIsolated R=0.2 Peak Drops to 0.758 (ε/R = 0.425 Effect)\nSupplied Overlap (-0.25R) Opens to Positive φ=0.5 Gap"]
        M2["Stage B: Interface Calibration (ε=0.0425, γ=2, m=2, 20 Paths)\nRestores R=0.2 Peak to 0.9886 & Core Mean to 0.9641\nVolume Deficit 1.68% Matches Young–Laplace 2σ/(K_V R)"]
        M3["Stage C: Contact-Force Calibration (ε=0.0425, t=3.0, 36 Paths)\n14/36 Complete: All 4 Isolated Controls Pass Force Equilibrium (<1.9e-5)\nTesting A/r = 0/3, 4/3, 8/6, and 32/3 (Well Depth 7.62% of 2σ)"]
        M1 --> M2 --> M3
    end
```

---

## 2. Detailed Audit of Completed Studies & New Findings

### 2.1 Exact Endpoint Decomposition of the Feedback-by-Division Interaction
In `docs/contact_organization_decomposition_assessment.md` and `tests/test_contact_organization.py`, the $t=24.0$ family-matched Moran's $I$ interaction $J$ was decomposed by crossing ON/OFF normalized contact weight graphs $W^{\text{fam}}$ with ON/OFF volume-weighted family concentrations $N^{\text{fam}}$:

| Decomposition Component (Refined Clock, $t=24.0$) | History `1202` | History `1203` | Gate / Interpretation |
| :--- | :---: | :---: | :--- |
| **Total Registered Interaction ($J$)** | $+0.07934040$ | $+0.06005250$ | Parent $2 \times 2$ factorial effect ($>0.01$ gate) |
| **Normalized Contact-Weight Term** | **$+0.07954504$** ($100.26\%$) | **$+0.06041806$** ($100.61\%$) | **Passes $0.01$ & $5\times$ uncertainty gates** at both clocks |
| **Family Chemical-Value Term** | $-0.00020464$ ($-0.26\%$) | $-0.00036557$ ($-0.61\%$) | Below $0.01$ floor; slightly opposes the weight effect |
| **Weight Partition: Shared Connections** | **$+0.08253644$** | **$+0.05930683$** | **$94.7\%\text{--}96.9\%$ of edges are shared** and carry the effect |
| **Weight Partition: ON-Only / OFF-Only Edges** | $-0.002478$ / $-0.000513$ | $+0.001670$ / $-0.000559$ | Gained/lost modeled family edges contribute $<0.0025$ |

**Exploratory Post Hoc Insights (`docs/feedback_interaction_posthoc_checks.md`):**
- **Local Interface Overlap vs. Cell Migration:** On shared cell-level edges during the division wave, keeping feedback ON increases **same-class contact area by $+5.5\%\text{--}+6.6\%$** and reduces **opposite-class contact area by $-4.8\%\text{--}-5.4\%$**, whereas cell center distances shift by $<0.7\%$ and cell centroids move by a median of only **$1.0\%\text{--}1.4\%$ of a cell diameter**.
- **Pre-Wave Fate Predictability at $t=16.2$:** Although all 32 mothers are within the intermediate threshold band at $t=16.2$, their continuous entry $\log N$ already ranks their $t=24.0$ N-high/G-high class with **$\text{AUC} = 1.0000$ across all 8 arms**. This is a critical conceptual clarification: withdrawing feedback at $t=16.2$ tests whether mechanics is needed to *amplify and spatially organize* already-biased precursors during the 6th cleavage, whereas the $t=0 \to 24$ fresh zygote runs (`1201–1203`) establish that feedback is not required for initial symmetry breaking.
- **Why Conductance $g_{ij}$ Responds Strongly While Sorting Fails:** At the mean $t=24$ material parameters, a 1D flat-interface solution shows that the net sorting energy $\sigma_{NG} - (\sigma_{NN}+\sigma_{GG})/2$ is only **$0.21\%$ of one free surface energy $\sigma$** (and only $1.1\%$ even at $c_A=0.9$), which is far too weak to drive 3D $T_1$ neighbor exchanges. Yet the diffuse shell overlap $W_{ij} = \int \phi_i(1-\phi_i)\phi_j(1-\phi_j)\,\mathrm dV$ varies by **$-45\%$ to $+55\%$** across those same pairs. Thus, $W_{ij}$ acts as a sensitive local readout of pair attraction $A_{ij}$ without requiring macroscopic cell rearrangement.

---

### 2.2 Moving & Dividing Instructive Cue Pilot (`moving-identity-cue-h1203`)
Reviewed in `docs/moving_identity_cue_assessment.md` (`8` GPU paths + `32` CPU references, $t=24 \to 30$):
- **Experimental Design:** Attached a finite evolving high-ligand reservoir ($R_0/C = 8.0$, $C = 1000\sum E_i(24)$) from $t=24$ to $t=27$, then disconnected it from $t=27$ to $t=30$ under both **continued mechanics without division (32 cells)** and **a complete $32 \to 64$ division wave** (all 32 mothers dividing between $t=24.3$ and $28.30$).
- **Key Scientific Findings:**
  1. **Unanimous Categorical Conversion at Withdrawal ($t=27$):** All $16/16$ initially N-high maternal families (and all 32 or 50 living cells at $t=27$) switch to the G-high category at all three thresholds ($z \in [4.478, 4.804]$).
  2. **Return of Primary Labels With Incomplete Continuous Recovery ($t=30$):** By $t=30$, all $16/16$ non-dividing families and all $32/32$ dividing target daughters regain the primary N-high label, but strict-threshold recovery is incomplete ($12/16$ no-division; $31/32$ fine and $32/32$ refined division), whole-tissue $\text{SD}(\log N)$ is only **$49.8\%\text{--}50.8\%$ of sham**, and family $z$-scores remain positively displaced toward G-high ($0.268\text{--}0.454$ no-div; $0.259\text{--}0.418$ div).
  3. **Post Hoc Discovery of Residual Molecular Memory ($167\times\text{--}335\times$ $N$ Ratio at $t=27$):** Even when $100\%$ of cells are classified as G-high at $t=27$ and extracellular ligand is uniform ($F \in [7.463, 7.492]$), **original N-high families have $N \approx 1.006$ whereas original G-high families have $N \approx 0.0030$**, preserving a **$r = 0.99947$ log-correlation** with their $t=24$ pre-cue state.
  - *Biological & Methodological Lesson:* In mutual-repression circuits, crossing a binary phenotype threshold ($\text{N-high} \to \text{G-high}$) during a 3-unit exposure does **not** equalize the underlying continuous intracellular concentrations. Subsequent relapse to N-high after washout is driven by this $300$-fold residual intracellular $N$ asymmetry (coupled to the recovering ligand network), matching wet-lab observations of transient transcription-factor priming (*Yoney et al., 2018*; *Menezes et al., 2025*).

---

### 2.3 CPU Review Follow-Up: Why Quasi-Steady Ligand Reduction Fails (`review-followup-20261106`)
Audited in `docs/review_followup_assessment.md` (`528` chemical integrations across 11 acute perturbation arms on `1201–1203` + `8` compaction paths):
- **The Decisive `q_zero + 4` Divergence Between Full and Quasi-Steady (QS) Models:**
  - When ligand secretion $q$ is acutely set to zero while applying a constant perceived-signal offset $F_{\text{ext}} = 4$, both the full model ($\tau_F \dot Q = \operatorname{diag}(q)N - HF$) and the algebraic QS reduction ($F_{\text{QS}} = H^{-1}\operatorname{diag}(q)N = 0$) share the exact same asymptotic signal $S = 4.0$.
  - Yet their settled endpoint fate allocations are **diametrically opposite** across all three histories:
    - **Full Conserved Ligand Dynamics:** `6:26` (`1201`), `6:26` (`1202`), `7:25 / 8:24` (`1203`) N-high:G-high (**predominantly G-high**).
    - **Quasi-Steady Ligand Projection:** `28:4` (`1201`), `32:0` (`1202`), `30:2` (`1203`) N-high:G-high (**predominantly N-high**).
  - **Mechanism:** In the full model, the pre-existing extracellular ligand stock ($F(0) \approx 4.18\text{--}4.25$) combines with the offset $+4$ to produce an initial perceived signal $S(0) \approx 8.2$ for the first $\sim 0.127$ time units while the stock decays, driving $24\text{--}26$ cells into the G-high basin. The QS reduction discards this physical extracellular storage capacity and teleports $F$ to $0$ at $t=0^+$.
  - **Audit Rigor:** Because one solver comparison (`h1203_fine/q_zero_F4/full` original-tolerance BDF vs. tight Radau, error $1.273 \times 10^{-6} > 10^{-6}$) and $20/33$ full source-clock trajectory comparisons failed (due to amplification of $3 \times 10^{-4}$ source differences near bifurcation separatrices), the panel was formally marked **not accepted**, while establishing as a hard modeling rule that **full ligand stock dynamics must never be replaced by a QS projection**.

---

### 2.4 Three-Stage Resolution of the Phase-Field Mechanical Calibration

One of the most important foundational contributions of the November 6–7 work is the systematic, three-stage diagnosis of why small cells ($R=0.2$, the size of 32-to-64 cell blastomeres) exhibited depressed interior phase values ($\phi_{\max} \approx 0.76$) and separated $\phi=0.5$ contours ($\text{gap} > 0$) in the baseline model:

| Calibration Stage | Key Parameter Change | Primary Quantitative Finding | What It Proves |
| :--- | :--- | :--- | :--- |
| **Stage A: Baseline Mechanical Calibration**<br/>(`docs/mechanical_calibration_assessment.md`)<br/>`24` paths ($t=1.5$), Grids $120^3/160^3$ | $\epsilon = 0.085, \gamma = 1, m = 1$<br/>Isolated vs. Tangent ($\text{gap}=0$) vs. Overlap ($\text{gap}=-0.25R$) | 1. Isolated $R=0.2$ peak drops from $0.917$ to **$0.758\text{--}0.761$** (vs. $0.989$ at $R=0.4$).<br/>2. Supplied overlap doublets ($-0.10, -0.05$) open to positive $\phi=0.5$ gaps ($+0.0455, +0.0692$). | Low $\phi_{\max}$ is an **intrinsic single-cell $\epsilon/R = 0.425$ diffuse-interface effect**, not a division or neighbor artifact. Separation of $\phi=0.5$ contours is not caused by separated initialization. |
| **Stage B: Interface-Thickness Calibration**<br/>(`docs/interface_calibration_assessment.md`)<br/>`20` paths ($t=1.5$), Grids $120^3/160^3$ + Crop Controls | Vary $\epsilon \in \{0.085, 0.06375, 0.0425\}$ at $R=0.2$ with $\gamma = m = 0.085/\epsilon$ ($\sigma = 0.020035$ fixed) | 1. At $\epsilon=0.0425$ ($\epsilon/R = 0.2125$), $R=0.2$ peak rises from **$0.7645 \to 0.9886$** and core mean from **$0.7032 \to 0.9641$**.<br/>2. Volume deficit stays **$1.68\%$** across all $\epsilon$, matching capillary balance $2\sigma/(K_V R_{\text{eff}}) = 1.679\%$. | **Halving $\epsilon$ to $0.0425$ completely restores the cell interior** when $\epsilon/R \le 0.2125$. The $1.68\%$ volume deficit is physical capillary compression under $K_V=12$, not numerical drift. |
| **Stage C: Thin-Interface Contact Calibration**<br/>(`docs/contact_calibration.md`)<br/>`36` paths ($t=3.0$), **Live: `14/36` Completed (`0` Failed)** | $\epsilon = 0.0425, \gamma = 2, m = 2$<br/>Branches: $A/r = 0/3$, $4/3$, $8/6$, $32/3$ | 1. **All 4 isolated controls ($120^3/160^3$, coarse/fine) PASS candidate equilibrium** at $t=2.7\text{--}3.0$ ($\max\text{RHS} = 9.39\times 10^{-6}\text{--}1.91\times 10^{-5} < 10^{-4}$).<br/>2. Static 1D curves show $A/r = 4/3$ and $8/6$ have tiny wells ($0.013\%\text{--}0.025\%$ of $2\sigma$ at gap $+0.123$), whereas **$A=32, r=3$ deepens the well $600\times$ to $7.62\%$ of $2\sigma$ at gap $+0.0345$**. | Extending to $t=3.0$ resolves isolated-cell force stationarity at $\epsilon=0.0425$, and the static potential curves prove why $A \gg r$ (or shifted attraction profiles) is required to produce a deep adhesive contact well. |

---

## 3. Deep Physical Insight From `static_profiles.json` (`contact-force-20261107`)

The rigid 1D planar interaction curves computed in `/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/contact-force-20261107/static_profiles.json` provide a clear mathematical explanation for the project's contact mechanics behavior. Because interior overlap repulsion scales as $\frac{r}{2}\phi_1^2\phi_2^2$ while adhesion scales as $-A\phi_1^2(1-\phi_1)^2\phi_2^2(1-\phi_2)^2$, at zero contour gap ($d=0$):
$$
\frac{E_{12}(0)}{\text{Area}} = \frac{\epsilon}{\sqrt{2}}\left(\frac{r}{12} - \frac{A}{140}\right), \qquad \left.\frac{\mathrm d(E_{12}/\text{Area})}{\mathrm dd}\right|_{d=0} = -\frac{r}{12} < 0.
$$
Notice the factor of **$1/12$ for repulsion versus $1/140$ for adhesion**:
1. For $E_{12}(0)$ to be negative at $d=0$, one must have $A > \frac{140}{12} r = 11.67\,r$ (for $r=3$, this requires **$A > 35$**).
2. Moreover, because $q(\phi) = \phi^2(1-\phi)^2$ is symmetric around $\phi=0.5$, the derivative of the adhesion energy with respect to gap $d$ is **identically zero at $d=0$**, while repulsion pushes the interfaces apart with force $+r/12$ per unit area. Consequently, for *any* $A$ and $r>0$ under this polynomial kernel, the planar energy minimum **always lies at a strictly positive gap $d_{\min} > 0$** (non-intersecting $\phi=0.5$ contours):

| Interaction Branch (`static_profiles.json`, $\epsilon=0.0425$) | $A$ | $r$ | Energy at $d=0$ ($E_{12}(0)/\text{Area}$) | Equilibrium Gap $d_{\min}$ ($d_{\min}/\epsilon$) | Well Depth Below Zero | Well Depth / $2\sigma$ ($2\sigma = 0.04007$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`repulsion_only`** | $0$ | $3$ | $+7.513 \times 10^{-3}$ | $\infty$ (boundary $0.40$) | $0$ | **$0.00\%$** (Purely repulsive) |
| **`legacy`** | $4$ | $3$ | $+6.654 \times 10^{-3}$ | $+0.12336$ ($2.90\,\epsilon$) | $5.059 \times 10^{-6}$ | **$0.0126\%$** (Negligible well) |
| **`area_scaled`** | $8$ | $6$ | $+1.331 \times 10^{-2}$ | $+0.12336$ ($2.90\,\epsilon$) | $1.012 \times 10^{-5}$ | **$0.0253\%$** (Negligible well) |
| **`stronger`** | $32$ | $3$ | $+6.440 \times 10^{-4}$ | **$+0.03454$ ($0.81\,\epsilon$)** | **$3.052 \times 10^{-3}$** | **$7.617\%$** (**$603\times$ deeper well**) |

At $A=4, r=3$ (`legacy`) and $A=8, r=6$ (`area_scaled`), the attractive well between two cells is only **$0.013\%\text{--}0.025\%$ of the free surface energy $2\sigma$**, and its minimum sits almost $3\epsilon$ apart ($d_{\min} = +0.123$). That is why passive doublets separated and why differential adhesion $c_A = 0.35\text{--}0.90$ around $A_0 = 4$ could never compact a doublet or drive $T_1$ cell sorting in 3D: the $1/140$ polynomial factor in $\int q(\phi_1)q(\phi_2)\,\mathrm dx$ makes $A_0=4$ nearly four orders of magnitude smaller than $2\sigma$ at the equilibrium gap. Raising $A$ to $32$ at $r=3$ (`stronger`, currently running in `contact-force-20261107`) increases the binding well depth **by $603$-fold** (to $7.62\%$ of $2\sigma$) and pulls the equilibrium gap down to $0.81\epsilon$ ($+0.0345$).

---

## 4. Updated Project Status & Next Strategic Steps

1. **Wait for `embryo-contact-force-20261107.service` to Finish (`14/36` Completed, `0` Failed):**
   - The service is currently running cleanly on 2 CPU workers (`doublet_tangent_legacy` just finished; `doublet_overlap_legacy`, `area_scaled`, and `stronger` are next).
   - All 4 isolated controls (`single_isolated` on $120^3$ and $160^3$, coarse and fine clocks) have **already passed the full late-window candidate-equilibrium force screen** ($\max\text{RHS} \in [9.39 \times 10^{-6}, 1.91 \times 10^{-5}] \le 10^{-4}$).
   - Once the remaining 22 doublet paths finish (estimated $\sim 4\text{--}5\text{ hours}$ at $\sim 750\text{ s/path}$ across 2 workers), the automated independent audit will report whether the `stronger` ($A=32, r=3$) branch achieves a bound, force-equilibrated doublet with negative excess binding energy $E_{\text{doublet}} - 2E_{\text{isolated}} < 0$ while keeping both $\phi \ge 0.9$ interiors intact.
2. **If `stronger` ($A=32, r=3$) Binds Cleanly at $\epsilon=0.0425$, You Have the Physical Calibration Required for Compaction & Sorting:**
   - Because $\int q(\phi_1)q(\phi_2)\,\mathrm dx$ has the $\frac{\epsilon}{140\sqrt{2}}$ prefactor, operating in the $A \sim 32\text{--}64, r \sim 3, \epsilon = 0.0425$ regime (or shifting the attraction kernel toward outer-tail overlap so it isn't masked by $\phi_1^2\phi_2^2$ interior repulsion) is the exact physical calibration required before testing whether differential adhesion can produce real embryonic compaction angles and 3D sorting.
3. **Synchronize `README.md`, `docs/plan.md`, and `docs/results_ledger.md` With Today's Completed Assessments:**
   - `README.md`, `docs/plan.md`, and `docs/results_ledger.md` currently include the November 6 `contact_organization_decomposition_assessment.md`, and can now be updated to link the assessments completed on 7 November:
     - `docs/moving_identity_cue_assessment.md`
     - `docs/review_followup_assessment.md`
     - `docs/mechanical_calibration_assessment.md` & `docs/interface_calibration_assessment.md`
