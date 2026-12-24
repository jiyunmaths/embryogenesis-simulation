# Whole-Project Synthesis: Biological Verification Against Wet-Lab Findings, Recent Factorial & GPU Advances, and Strategic Acceleration Roadmap

**Date:** 6 November 2026  
**Project:** `embryogenesis-simulation`  
**Scope:** Holistic evaluation of the entire project—spanning both the **Gierer–Meinhardt (GM) reaction–diffusion framework** ($N=3$ fresh zygotes `1101–1103`, $N=3$ mature-reset embryos `7–9`) and the **intracellular $N/G$ + extracellular $F$ gene-regulatory framework** ($N=3$ fresh zygotes `1201–1203` through 32 cells, $N=2$ whole-generation $32 \to 64$ division waves and $2 \times 2$ feedback-withdrawal factorials in `1202, 1203`, plus the November 6 developmental GPU speed optimization)—comparing every major finding against published wet-lab embryology and laying out an actionable roadmap to accelerate the project toward its core objectives.

---

## Part 1: Whole-Project Architecture & What Has Been Built

The project asks a foundational question in developmental systems biology (`README.md`):
> *"How much developmental organization can a small set of mathematical rules explain from a single zygote without prescribed cell-type labels?"*

It evaluates three distinct developmental outcomes separately:
1. **Objective 1 (O1) — Signaling Symmetry Breaking:** Emergence of sustained chemical or transcriptional heterogeneity from a homogeneous zygote across progressive 3D cleavages.
2. **Objective 2 (O2) — Cell Identity, Inheritance & Population Regulation:** Stability of cell states across mitosis, response to microenvironmental transplants or exogenous cues, and proportion recovery after cell ablation.
3. **Objective 3 (O3) — Morphological / Geometric Symmetry Breaking:** Emergence of spatial cell sorting, tissue layering, cavity formation, or a new macroscopic body axis driven by chemical-to-mechanical feedback.

```mermaid
flowchart LR
    subgraph Model["3D Deformable Phase-Field Embryo (120³ Grid)"]
        M1["3D Cell Shapes φ_i(x,t)\nProgressive Furrow Cleavage (1 → 16 → 32 → 64)"]
        M2["Contact Graph g_ij & Exposed Cortex u_i\nApical–Basal Polarity p_i"]
        M3A["Branch A: Gierer–Meinhardt (a_i, b_i)\nActivator–Inhibitor + Basal ρ / Saturation κ"]
        M3B["Branch B: Mammalian ICM Circuit (N_i, G_i, F_i)\nMutual Repression + Secreted Ligand F"]
        M1 --> M2
        M2 --> M3A
        M2 --> M3B
        M3A -->|Tension γ_i, Adhesion A_ij, Polarity χ| M1
        M3B -->|N-Dependent Tension c_γ & Adhesion c_A| M1
    end

    subgraph Outcomes["Evaluated Developmental Outcomes"]
        O1["O1: Symmetry Breaking\nAchieved in 100% of Fresh Cohorts"]
        O2["O2: Identity, Inheritance & Proportions\nAchieved as Collective Network State;\nNo Autonomous Epigenetic Lock"]
        O3["O3: Sorting & Shape Symmetry Breaking\nBounded Negative / O(3) Shape Null;\nLocal Clonal + Feedback Contact Bias Only"]
    end

    Model --> Outcomes
```

---

## Part 2: Biological Verification — Which Results Align With Wet-Lab Findings?

When we compare the project's full body of audited simulations against wet-lab developmental biology (specifically **mammalian preimplantation embryogenesis**, **stem-cell micropatterns/organoids**, and **zebrafish/Xenopus signaling assays**), a sharp, mechanistically informative division emerges: **the model's collective signaling, timing, proportion regulation, and cleavage-inheritance dynamics align closely with wet-lab data, whereas its 3D tissue morphogenesis and single-cell niche reprogramming diverge.**

### 2.1 Results That Strongly Align With Wet-Lab Biology

| Project Result & Audited Source | Wet-Lab Experimental Counterpart | Why the Alignment Is Biologically Meaningful |
| :--- | :--- | :--- |
| **1. Uncommitted Blastomere Cleavages ($1 \to 32$ Cells) Followed by Collective Bifurcation at the 32-Cell Stage**<br/>(`docs/fresh_regulatory_history1203_assessment.md`, `docs/cue_equilibria_assessment.md`)<br/>Across $N=3$ zygotes (`1201–1203`), all $186/186$ dividing mothers during $1 \to 32$ cells remain in an uncommitted intermediate $N/G$ state. Only at $t=17.55\text{--}18.30$ (32 cells) does the system escape the 31-mode unstable saddle into balanced `16:16` / `15:17` N-high:G-high states. | **Mouse Morula-to-Blastocyst ICM Specification**<br/>(*Chazaud et al., 2006*; *Plusa et al., 2008*; *Saiz et al., 2016, 2020*)<br/>Up to the 16-to-32-cell stage, individual mouse blastomeres co-express both NANOG and GATA6 at intermediate levels. Resolution into salt-and-pepper Epiblast (NANOG+) and Primitive Endoderm (GATA6+) occurs specifically during the 32-to-64-cell window via FGF4-mediated lateral inhibition. | The simulation was **not** hard-coded to wait until 32 cells; rather, progressive cleavage dilution and changing contact conductances naturally prevent premature commitment until the 32-cell graph supports collective escape from the co-expressing saddle. |
| **2. Proliferation-Compatible Patterning & Maternal Role Retention Across the $32 \to 64$ Wave**<br/>(`docs/whole_generation_memory_recovery_assessment.md`, `docs/whole_generation_history1202_assessment.md`)<br/>In `1202` and `1203`, asynchronous 32-to-64 mitosis overlaps fate resolution without delaying onset, yields `30:34` and `32:32` splits, and retains $100\%$ of already-resolved maternal roles (`40/40` in `1203`, `24/24` in `1202`), whereas two-variable GM cleavage (`1101`; `docs/inheritance_pilot_assessment.md`) lost `10/16` high-activator daughters. | **Live-Imaged 32-to-64-Cell ICM Lineage Trees**<br/>(*Morris et al., 2010*; *Saiz et al., 2016*; *Xenopoulos et al., 2015*)<br/>In live mouse embryos, cells that resolve their NANOG/GATA6 ratio before the 6th cleavage faithfully transmit their EPI or PrE identity to both daughters during the 32-to-64 division wave, whereas cells dividing earlier remain bipotent. | Demonstrates why mammalian embryos use **intracellular mutual repression ($N/G$) coupled to a ligand ($F$)** rather than a pure Turing activator–inhibitor pair ($a/b$): intracellular bistability buffers daughters against volume-halving dilution during cytokinesis. |
| **3. Dual Origin of Local Homotypic Clustering (Passive Clonal Packing + Active Differential Adhesion/Tension)**<br/>(`docs/division_feedback_assessment.md`, `docs/division_feedback_history1203_assessment.md`)<br/>In both `1202` and `1203`, the $2 \times 2$ factorial proves that $\sim 70\%$ of the 32-to-64 jump in family-level Moran's $I$ ($\Delta_{\text{OFF}} = +0.196, +0.134$) comes from passive cleavage geometry, while active N-dependent tension/adhesion adds a significant $\sim 30\%$ positive interaction ($J = +0.0793, +0.0601$) without changing cell fates (`30:34`, `32:32`). | **Clonal Micro-Clusters & Differential Contractility in the ICM**<br/>(*Meilhac et al., 2009*; *Maître et al., 2016*; *Yanagida et al., 2022*)<br/>In early blastocysts, stationary sister cells naturally form small clonal clusters during cleavage, and differential actomyosin contractility / cadherin adhesion biases homotypic contact areas between EPI and PrE cells *without* altering initial NANOG:GATA6 fate specification ratios when contractility (Myh9/blebbistatin) is perturbed. | The November 5–6 factorial result directly mirrors wet-lab myosin/adhesion perturbations: inhibiting mechanical feedback leaves the `30:34` / `32:32` transcriptional ratio intact while measurably reducing homotypic contact correlation. |
| **4. Stage-Dependent Proportion Regulation After Cell Ablation**<br/>(`docs/regulatory_comparator_assessment.md`, `docs/retained_space_assessment.md`, `docs/population_regulation_assessment.md`)<br/>Ablating N-high or G-high cells in *early* tissues triggers compensatory fate reallocation, whereas ablating cells in *mature* tissues (with physical extracellular space retained) yields $0/16$ recovery. Pure GM kinetics never regulate proportions (`0/3`). | **Embryonic Laser Ablation & Chimera Scaling**<br/>(*Saiz et al., 2020*; *Raina et al., 2021*; *Kato & Gurdon, 1993*)<br/>Two-photon laser ablation of EPI or PrE cells in mouse embryos triggers compensatory conversion *only* during the early uncommitted window (32–64 cells); ablations in mature blastocysts (>64–100 cells) fail to convert committed cells. | Captures the exact dynamical transition from **community-regulated plasticity** (near the intermediate saddle) to **attractor lock-in** once cells descend into deep intracellular $N/G$ wells. |
| **5. Asymmetric Reprogramming Under Exogenous Ligand Manipulation & Washout**<br/>(`docs/sustained_cue_assessment.md`, `docs/cue_equilibria_assessment.md`)<br/>Exogenous ligand outside $S \in [2.088, 5.175]$ switches $96/96$ cells. After withdrawal, $34/48$ High-Cue ($\text{N} \to \text{G}$) targets retain G-high at $t=24$, whereas only $2/48$ Low-Cue ($\text{G} \to \text{N}$) targets stay N-high because endogenous N-secretion drives the tissue back across the unstable intermediate saddle. | **Exogenous FGF4 vs. FGFR/MEK Inhibition Washout**<br/>(*Yamanaka et al., 2010*; *Nichols et al., 2009*; *Saiz et al., 2020*)<br/>Transient high exogenous FGF4 converts ICM cells into PrE (GATA6+) that largely remain GATA6+ after washout. Conversely, transient MEK/FGFR inhibition pushes all cells to NANOG+, but washing out the inhibitor before late blastocyst causes rapid re-diversification into GATA6+ cells because NANOG+ cells immediately secrete endogenous FGF4. | Provides an exact dynamical systems explanation (**non-reciprocal autocrine ligand feedback**) for a classic experimental asymmetry in stem-cell and embryo pharmacology. |
| **6. Initiation vs. Maintenance Hysteresis & Architecture-Gated Signaling**<br/>(`docs/fresh_zygote_maintenance_assessment.md`, `docs/polarity_conductance_controls_assessment.md`, `docs/moving_contact_law_assessment.md`)<br/>Contact remodeling suppresses linear homogeneous growing modes ($\max \operatorname{Re}\lambda < 0$), blocking de novo initiation from near-uniform starts while already-established patterns persist for 240 time units in local subcritical bistability. | **Mechano-Chemical Hysteresis in Organoids & Zebrafish**<br/>(*Xue et al., 2025*; *Autorino et al., 2026*; *Kaminaga et al., 2006*)<br/>In intestinal organoids (*Xue et al., 2025*), mechanical inflation/contractility perturbation before crypt budding blocks pattern initiation, but the same perturbation after budding leaves established crypts intact. In zebrafish (*Autorino et al., 2026*), cell adhesion remodels interstitial transport to gate Nodal/Lefty patterning. | Demonstrates that morphogen patterning in deforming tissues operates in a **subcritical hysteretic regime** where the geometric window for pattern initiation is narrower than the window for pattern maintenance. |

---

### 2.2 Results That Do NOT Align With Wet-Lab Findings (And Why)

Equally important for a rigorous publication is recognizing where the simulation **diverges** from living embryos and identifying the exact missing physics or biology responsible:

| Simulation Result | Wet-Lab Reality | Root Cause in the Current Model |
| :--- | :--- | :--- |
| **1. Absence of Cell Sorting & Epithelial Layering**<br/>(`docs/moving_mechanics_assessment.md`, `docs/division_feedback_history1203_assessment.md`)<br/>Even when N-dependent tension/adhesion increases family Moran's $I$ by $+0.060\text{--}+0.079$, cells do **not** exchange neighbors to segregate into an inner EPI core and outer PrE layer. | Between 64 and 128 cells, salt-and-pepper EPI and PrE cells physically sort into two segregated tissue layers (*Plusa et al., 2008*; *Meilhac et al., 2009*; *Yanagida et al., 2022*). | **Jamming in 3D Overdamped Phase Fields & Missing Luminal Boundary:** In a tightly packed 3D sphere without active lamellipodial protrusion, velocity alignment, or a fluid-filled blastocoel cavity where PrE cells become trapped by apical polarity (aPKC/Dab2), passive interface attraction $A_{ij}$ ($c_A=0.35\text{--}0.90$) cannot overcome the geometric energy barrier of 3D $T_1$ neighbor exchanges. |
| **2. Persistent $O(3)$ Shape Null & Cleavage Rounding (No Cavitation or Axis Elongation)**<br/>(`docs/fresh_regulatory_history1203_assessment.md`, `docs/whole_generation_history1202_assessment.md`)<br/>Feedback alters 32-cell axis ratios by $<0.62\%$, and the 32-to-64 division wave makes the aggregate **$6.5\%\text{--}11.4\%$ rounder** (`1.07–1.10`), with no internal cavity. | At 32–64 cells, mammalian embryos form a pressurized fluid-filled blastocoel via microlumen coarsening (*Dumortier et al., 2019*), and later embryoids/gastruloids break spherical symmetry to elongate along an anteroposterior axis (*Nissen et al., 2018*). | **Missing Fluid Hydraulics & Planar Cell Polarity (PCP):** The model has no extracellular fluid/osmotic pressure field to inflate a blastocoel, no tight-junction paracellular seal, and only radial apical–basal polarity $\mathbf p_i$ (no planar cell polarity or active nematic stress to drive convergent extension). Moreover, dividing along the longest cell axis (Hertwig's rule) naturally isotropizes cell and tissue aspect ratios. |
| **3. Dispensability of Apical–Basal Polarity for Lineage Specification**<br/>(`docs/fresh_zygote_formation_assessment.md`, `docs/fresh_regulatory_history1203_assessment.md`)<br/>In all fresh zygote runs (`1101–1103` and `1201–1203`), setting $\chi = 0$ vs. $\chi = 0.35$ produces **identical onset times and identical `16:16` / `15:17` lineage assignments**. | In mammalian embryos, outer apical polarity (Par6/aPKC) is **causally required and sufficient** for the first lineage decision (Trophectoderm vs. ICM) by sequestering AMOT/LATS to inhibit Hippo and drive nuclear YAP/CDX2 (*Maître et al., 2016*; *Korotkevich et al., 2017*). | **Unidirectional Coupling ($\text{Chemistry} \to \text{Polarity} \to \text{Mechanics}$ Only):** In `README.md`, $\mathbf p_i$ is driven by exposed cortex $\mathbf u_i$ and modulates mechanical surface tension $\gamma_i(\mathbf x)$, but **neither $\lVert\mathbf p_i\rVert$ nor $\mathbf u_i$ feeds back into the reaction/regulatory equations**. Thus, outer cells have no mechanotransduction pathway (like Hippo/YAP) to distinguish them transcriptionally from inner cells. |
| **4. 100% Donor State Retention in Single-Cell Reciprocal Transplants**<br/>(`docs/daughter_context_assessment.md`)<br/>When single N-high and G-high cells swap intracellular states on 32- or 64-cell endpoints, $96/96$ transplanted states persist rather than being reprogrammed by their new local neighborhood. | Single early blastomeres or ICM cells grafted into a host niche of the opposite type frequently switch fate in response to local neighbor signaling (*Grabarek et al., 2012*; *Kato & Gurdon, 1993*). | **Flat Extracellular Gradients & Absence of Epigenetic Maturation:** At the chosen dimensionless transport length $\ell$, extracellular ligand $F_i$ differs by only **$3.04\%\text{--}8.65\%$** between N-high and G-high sites, leaving every site inside the bistable window $S \in [2.088, 5.175]$. Simultaneously, the intracellular $N/G$ switch reaches full bistable depth immediately upon pattern formation rather than maturing gradually via slow chromatin locking. |

---

## Part 3: Deep Audit of the November 5–6 Breakthroughs ($2 \times 2$ Factorial & GPU Speedup)

### 3.1 Factorial Separation of Material Feedback vs. Cleavage Packing (`1202` & `1203`)
A critical question raised by the $32 \to 64$ division wave was whether the rise in family-level Moran's $I$ resulted from active N-dependent tension/adhesion ($c_\gamma=0.25, c_A=0.35$) or purely from clonal duplication and geometric packing. Using the projection matrix $T \in \{0,1\}^{N_{\text{cells}} \times 32}$ in `embryo/division_feedback_assays.py` to map endpoint cells onto their 32 ancestral maternal families at $t=16.2$ (excluding original sister-family contacts):

| Metric / Observable ($t=24.0$, Refined Clock) | History `1202` (`docs/division_feedback_assessment.md`) | History `1203` (`docs/division_feedback_history1203_assessment.md`) | Scientific Interpretation |
| :--- | :---: | :---: | :--- |
| **No-Division, Feedback ON ($I_{\text{ON, no-div}}$)** | $-0.192326$ | $+0.037619$ | Baseline 32-cell contact organization with active $c_\gamma, c_A$ |
| **No-Division, Feedback OFF ($I_{\text{OFF, no-div}}$)** | $-0.253935$ | $-0.037788$ | Withdrawing feedback at $t=16.2$ lowers static 32-cell correlation by $0.0616\text{--}0.0754$ |
| **32→64 Wave, Feedback ON ($I_{\text{ON, div}}$)** | $+0.082753$ | $+0.231602$ | Full mechanochemical wave achieves positive family correlation in both histories |
| **32→64 Wave, Feedback OFF ($I_{\text{OFF, div}}$)** | $-0.058197$ | $+0.096143$ | Passive cleavage & packing alone shift $I$ upward without active feedback |
| **Division Effect with Feedback ($\Delta_{\text{ON}}$)** | **$+0.275078$** | **$+0.193983$** | Total family Moran's $I$ gain caused by the 32-to-64 division wave under feedback |
| **Division Effect without Feedback ($\Delta_{\text{OFF}}$)** | **$+0.195738$** ($71.2\%$ of $\Delta_{\text{ON}}$) | **$+0.133931$** ($69.0\%$ of $\Delta_{\text{ON}}$) | **Passive geometric/clonal packing contribution** ($\sim 70\%$ of total wave shift) |
| **Factorial Interaction ($J = \Delta_{\text{ON}} - \Delta_{\text{OFF}}$)** | **$+0.079340$** (fine: $+0.079217$) | **$+0.060052$** (fine: $+0.059826$) | **Active N-dependent material feedback excess** ($\sim 30\%$ of total wave shift; $>0.01$ gate) |
| **Conservative Timestep / Solver Uncertainty** | $2.08 \times 10^{-4}$ / $2.28 \times 10^{-8}$ | $4.01 \times 10^{-4}$ / $1.65 \times 10^{-8}$ | Interaction $J$ is $>149\times$ larger than numerical clock uncertainty |
| **Primary Onset / Confirmation ($t$)** | $18.30$ / $19.35$ (All 4 arms) | $17.55$ / $18.60$ (All 4 arms) | Fate specification timing is completely independent of material feedback |
| **Endpoint N-high : G-high Fate Split** | `15:17` (no-div) / `30:34` (wave) | `16:16` (no-div) / `32:32` (wave) | Address-level cell fates match $100\%$ between ON and OFF at all 3 thresholds |
| **Endpoint Aggregate Axis Ratio** | $1.1026$ (ON) vs. $1.1006$ (OFF) (no-div $1.244$) | $1.0721$ (ON) vs. $1.0700$ (OFF) (no-div $1.146$) | Tissue rounding during cleavage is driven by passive division packing, not $c_\gamma, c_A$ |

### 3.2 Developmental GPU Speed Optimization (`benchmark-development-rank2-batched-projection-v1`)
In `docs/development_speed_assessment.md` and `docs/division_feedback_optimized_resume.md`, two mathematical/CUDA optimizations were validated on the GTX 1080 Ti:
1. **Rank-2 Off-Diagonal Adhesion Factorization (`rank2_adhesion`):** Exploits $A_{ij} = A_0(1 + c_A r_i r_j)$ ($i \neq j$) to replace $O(N_{\text{cells}}^2 V_{\text{voxel}})$ pairwise summations with two global reductions ($\sum_j q_j$ and $\sum_j r_j q_j$), matching direct pairwise evaluation to $\le 1.78 \times 10^{-15}$ chemical log error.
2. **Batched CUDA Pressure Projection (`batched_projection`):** Batches active-cell volume projections into a single CUDA launch, matching serial double+carry phase fields to $\le 6.83 \times 10^{-12}$.
3. **Speedup & Multi-Epoch Overlap Verification:** Achieved a **$1.180\times\text{--}1.259\times$ checked-step speedup ($15.2\%\text{--}20.6\%$ step-time reduction)** across 32, 38, 53, and 64 cells, and reproduced the retained original-backend History `1203` trajectory across the $t=20.7 \to 21.6$ overlap window to $1.33 \times 10^{-15}$ chemical log accuracy.

---

## Part 4: Gap Analysis Against Project Objectives & Priorities

| Objective / Priority (`README.md` & `docs/plan.md`) | Current Status | Key Achievement | Remaining Gap |
| :--- | :---: | :--- | :--- |
| **Objective 1: Signaling Symmetry Breaking** | **Achieved (Aggregate)** | 100% formation in $N=3$ GM (`1101–1103`) and $N=3$ Regulatory (`1201–1203`) zygotes + $N=2$ 64-cell waves (`1202, 1203`). | 1. General geometric transport closure (`A/d`) fails on curved/skewed interfaces.<br/>2. Single-cell binary trajectory gates fail in `11/12` fresh regulatory arms and `7/8` factorial arms due to transient clock jitter at threshold knots. |
| **Objective 2: Identity, Inheritance & Proportion Regulation** | **Partially Achieved (Collective State)** | 100% retention in resolved mothers across 1 division; early ablation recovery; asymmetric reprogramming under opposing cues. | 1. No autonomous epigenetic lock (states depend on ligand balance).<br/>2. Post-cue endpoints at $t=24$ remain in active reorganization ($\text{RHS} \sim 1$).<br/>3. Tested across 1 resolved division wave ($32 \to 64$), not multiple post-resolution generations. |
| **Objective 3: Morphological / Shape Symmetry Breaking** | **Bounded Negative Established** | Proven that scalar tension/adhesion + radial polarity yield $<0.7\%$ axis change at 32 cells, round the tissue by $6.5\%\text{--}11.4\%$ at 64 cells, and bias local family contacts ($J = +0.060\text{--}+0.079$) without sorting layers. | Achieving positive sorting, cavitation, or elongation requires missing physical mechanisms (lumen osmotic pressure, PCP/nematic stress, or polarity-to-surface trapping). |
| **Priority 7: Larger Cohort ($N=30\text{--}50$ Embryos)** | **Unstarted (0%)** | Current evidence rests on $N=3$ independent zygotes per framework. | Requires qualifying a fast mechanical surrogate (e.g., $72^3$ grid or local $48^3$ cell subgrids) to run 30–50 histories rapidly. |

---

## Part 5: How to Accelerate the Project to Achieve Its Objectives

```mermaid
flowchart TD
    Acc["Project Acceleration Strategy"] --> T1["Track 1: Stop Diminishing-Return Loops\n& Lock Manuscript Narrative (Immediate)"]
    Acc --> T2["Track 2: Algorithmic & GPU Speedups\nfor 64–128 Cells & N=30–50 Cohort (5×–50×)"]
    Acc --> T3["Track 3: Targeted Biophysical Extensions\nto Break the O3 & Polarity Nulls"]

    T1 --> T1a["Close 32→64 Feedback & Frozen Memory Loops\n(Already Proven in 1202 & 1203)"]
    T1 --> T1b["Run Zero-Cost Saved-Array Decomposition\nI(G_ON, N_OFF) vs. I(G_OFF, N_ON)"]
    T1 --> T1c["Update manuscript/sections.md\nwith Nov 1–6 Regulatory & Factorial Arc"]

    T2 --> T2a["Local Per-Cell Bounding-Box Phase Grids\n(36³–48³ Local vs. 120³ Full Box → 6×–12× Speedup)"]
    T2 --> T2b["Tiered CPU Reference Auditing\n(1 Primary Radau + Spot-Checked BDF → 4× Audit Speedup)"]
    T2 --> T2c["Coarse-Grid (72³) Phase-Carry Surrogate\nfor Priority 7 Cohort (N = 30–50 Histories)"]

    T3 --> T3a["Close the Polarity-to-Gene Loop (Hippo/YAP)\nCouple ||p_i|| or Exposure u_i to Transcription"]
    T3 --> T3b["Shorten Extracellular Ligand Range ℓ\nto Create Informative Local Niche Gradients"]
    T3 --> T3c["Add Lumen Pressure or Surface Trapping\nif Positive O3 Morphogenesis Is Desired"]
```

### Track 1: Immediate Research & Publication Velocity (Zero New Long GPU Runs)

1. **Close Completed Experimental Loops Without Over-Replication:**
   - The $2 \times 2$ division-feedback factorial is now proven across two independent backgrounds (`1202` and `1203`), the frozen daughter-context/sustained-cue/equilibrium arc is closed, and kinetics/transport screens are complete.
   - **Action:** Do not spend another 16–20 GPU hours running a third $2 \times 2$ factorial in History `1201` unless a reviewer specifically asks for $N=3$ on the 64-cell intervention, and do not launch additional frozen memory grids.
2. **Extract New Mechanistic Insight From Existing Disk Data in $<5$ Minutes:**
   - The exact $t=24.0$ endpoint arrays (`conductance`, `volumes`, `concentrations`) for all 4 arms of Histories `1202` and `1203` are already saved on disk.
   - **Action:** Compute the counterfactual family Moran's $I$ by swapping the feedback-ON contact graph $G^{\text{fam}}_{\text{ON}}$ with the feedback-OFF concentration vector $N^{\text{fam}}_{\text{OFF}}$ (and vice versa):
     $$
     I(G^{\text{fam}}_{\text{ON}}, N^{\text{fam}}_{\text{OFF}}) \quad \text{vs.} \quad I(G^{\text{fam}}_{\text{OFF}}, N^{\text{fam}}_{\text{ON}}).
     $$
     This immediately separates the $+0.0793 / +0.0601$ interaction into its **pure geometric conductance-remodeling share** versus its **continuous concentration-amplitude share** at zero simulation cost.
3. **Add a Margin-Tolerant Trajectory Gate Alongside the Strict Binary Gate:**
   - Currently, `4/4` arms in `1202` and `3/4` arms in `1203` fail the individual-cell categorical trajectory gate solely because 3–4 cells cross $\log(N/G) = \pm 0.5$ one observation step ($0.15$ units) earlier or later between fine and refined clocks during bifurcation, even though their continuous log-concentration trajectories agree to within $0.0076\text{--}0.0136$.
   - **Action:** Keep the strict binary gate recorded for provenance, but report a **distance-to-threshold margin check** (e.g., verifying that any transient clock disagreement occurs only when $|\log(N_i/G_i) \pm 0.5| < 0.02$) so that single-cell daughter retention (`40/40` and `24/24`) is formally qualified up to threshold-crossing jitter.
4. **Synchronize `manuscript/sections.md`:**
   - `manuscript/sections.md` and `manuscript/main.pdf` were last built on **29 October 2026**. Integrating the November 1–6 regulatory cohort (`1201–1203`), the $32 \to 64$ division waves, the $2 \times 2$ feedback-withdrawal factorials, the permissive vs. instructive cue assays, and the wet-lab alignment table above is the highest-leverage step toward publication.

---

### Track 2: Algorithmic & Computational Acceleration ($5\times\text{--}50\times$ Speedup)

While the November 6 `benchmark-development-rank2-batched-projection-v1` optimization achieved a **$1.18\times\text{--}1.26\times$ speedup**, each 64-cell study still takes **6.5 to 10.5 hours** on the GTX 1080 Ti because every cell $\phi_i(\mathbf x, t)$ is stored and updated on the **full $120^3$ ($1.728 \times 10^6$ voxel) domain**, and every GPU path spawns **4 full-window CPU reference integrations**.

| Bottleneck | Proposed Engineering Solution | Expected Speedup & Memory Gain | Qualification Requirement |
| :--- | :--- | :---: | :--- |
| **1. Full-Box $120^3$ Phase Fields per Cell (`N × 120 × 120 × 120`)** | **Local Per-Cell Padded Bounding-Box Grids (`N × 48 × 48 × 48`):**<br/>Following *Kuang et al. (2023)*, store and evolve $\phi_i$ and `carry_i` only on a dynamic local cubic subgrid centered on $\mathbf c_i$ with a $6\epsilon$ zero-padded halo, recentering integer box offsets when $\mathbf c_i$ shifts by $>1$ voxel. | **$6\times\text{--}12\times$ faster GPU mechanics** at 32–64 cells; **$15\times$ less GPU VRAM** (enables $128\text{--}256$ cells on a single 11 GB GTX 1080 Ti). | Verify that boundary occupancy on the local halo remains $<10^{-9}$ and run the same 8-state benchmark screen used in `docs/development_speed_benchmark.md`. |
| **2. Redundant 4-Solver CPU Reference Sweeps on Every Arm** | **Tiered Reference Auditing (1 Primary Radau Reference + Spot-Checked BDF Ladder):**<br/>Audits across $>1{,}000$ paths have proven that `amount_radau` at base and tight tolerances agrees to $< 10^{-9}$ and matches online SSP-RK2 to $\sim 10^{-6}$. Running 1 `amount_radau` reference on every path and reserving the 4-solver `Radau/BDF` ladder for 1 path per study cuts CPU reference work by **$75\%$**. | **$3\times\text{--}4\times$ reduction in CPU audit wall time** with zero change to GPU trajectories or primary Radau verification. | Pre-register the tiered audit rule in the study protocol while retaining the full 4-solver code for spot checks. |
| **3. Priority 7 Cohort ($N = 30\text{--}50$ Independent Zygotes)** | **Two-Fidelity Cohort Architecture ($72^3$ Phase-Carry Surrogate + $120^3$ Subset):**<br/>As outlined in Priority 7 of `docs/plan.md`, qualify the $72^3$ phase-carry solver (with the new rank-2 + batched-projection kernel) as the fast surrogate ($\sim 4.6\times$ fewer voxels than $120^3$), and run $120^3$ on a pre-specified $N=5$ calibration subset. | **$\sim 8\times$ faster per embryo** ($\sim 15\text{--}20\text{ min}$ per $1 \to 32$ zygote instead of $2.5\text{ hours}$), making $N=30$ feasible in a single day. | Measure surrogate-vs-$120^3$ discrepancy on `1201–1203` first and report surrogate calibration intervals explicitly. |

---

### Track 3: Targeted Biophysical Extensions to Unlock the Missing Biology (If Desired)

If the goal is to **publish the current study**, no equation changes are needed: the contrast between **successful collective chemical/regulatory organization (O1/O2)** and the **bounded negative morphomechanical sorting/shape outcome (O3)** is already a complete, rigorous thesis.

However, if the goal is to make the simulation **reproduce the missing wet-lab behaviors** (outer/inner TE-vs-ICM specification, steep local niche reprogramming, or physical layer sorting/cavitation), parameter tuning of the existing equations will not suffice—one of three minimal, biologically grounded equation extensions is required:

1. **To Align Polarity With Lineage Fate (Closing the Hippo/YAP Mechanotransduction Loop):**
   - *Why it fails now:* Apical polarity $\mathbf p_i$ (driven by cortical exposure $\mathbf u_i$) only alters mechanical surface tension $\gamma_i(\mathbf x)$, leaving intracellular transcription blind to whether a cell is on the outside or inside of the embryo.
   - *Minimal Equation Fix:* Add a weak cortical-exposure or polarity bias $\alpha_p \lVert\mathbf p_i\rVert^2$ (or $\alpha_u \lVert\mathbf u_i\rVert$) to the intracellular regulator equation (representing Hippo/YAP suppression in polarized outer cells vs. active Hippo in unpolarized inner cells). This single coupling links 3D inside/outside geometry directly to gene expression, reproducing positional TE/ICM or outer-PrE/inner-EPI bias.
2. **To Enable Single-Cell Niche Reprogramming (Steepening the Extracellular Gradient $\ell$):**
   - *Why it fails now:* In `docs/daughter_context_assessment.md`, swapped cells never switch because extracellular ligand $F_i$ varies by only $3\%\text{--}8\%$ across the tissue ($\ell^2 K_g$ diffuses ligand too globally relative to local uptake $U_i$).
   - *Minimal Equation Fix:* Reduce the dimensionless extracellular transport length $\ell$ (or increase cell-associated receptor uptake $U_i$ relative to $K_g$) so that local ligand concentrations around N-high clusters sit above the upper fold $S_{\max} = 5.175$ and around G-high clusters sit below $S_{\min} = 2.088$. Then, transplanting a single cell into an opposite-type cluster will naturally expose it to an instructive (non-permissive) local niche.
3. **To Achieve True Spatial Layer Sorting & Blastocoel Cavitation (O3):**
   - *Why it fails now:* Overdamped spheres with homotypic adhesion $A_{ij}$ jam in 3D without sorting into inner/outer layers.
   - *Minimal Equation Fix:* Couple apical polarity $\mathbf p_i$ of G-high (PrE-like) cells to surface/lumen affinity (trapping G-high cells at the exposed boundary $\mathbf u_i$ when they reach the surface, as shown experimentally by *Plusa et al., 2008* and *Yanagida et al., 2022*), or introduce a single scalar lumen volume variable $V_{\text{lumen}}(t)$ with osmotic growth pressure to model blastocoel cavitation.

---

## Summary Decision Matrix for Next Steps

| If the Immediate Priority Is... | Recommended Next Action | Estimated Effort |
| :--- | :--- | :---: |
| **1. Publishing the Completed O1/O2/O3 Story Rapidly** | Run the 5-minute read-only conductance-vs-concentration decomposition of the `1202/1203` factorial interaction $J$, then update `manuscript/sections.md` (untouched since Oct 29) with the Nov 1–6 regulatory zygote, $32 \to 64$ wave, $2 \times 2$ factorial, and cue-reprogramming results. | **1–2 hours (CPU/Text only)** |
| **2. Testing Apical Polarity ($\chi = 0.35$) During the $32 \to 64$ Wave** | Run the $32 \to 64$ division wave from the $t=16.2$ entry with full feedback ($c_\gamma=0.25, c_A=0.35, \chi=0.35$) using the newly qualified $1.25\times$ faster GPU backend to see if directional apical tension interacts with cytokinesis. | **~3.5 hours GPU time** |
| **3. Unlocking Positional Sorting or Niche Reprogramming in the Model** | Prototype either (a) short-range extracellular decay/transport ($\ell \downarrow$) so opposite niches become instructive, or (b) polarity/exposure-coupled gene regulation ($\mathbf p_i \to N/G$) to produce inside/outside spatial patterning. | **1–2 hours CPU prototyping** |
| **4. Scaling to 128 Cells or $N=30\text{--}50$ Embryos** | Implement the **local $48^3$ bounding-box phase-field kernel** to achieve a $6\times\text{--}12\times$ GPU speedup and $15\times$ VRAM reduction. | **1–2 days engineering + benchmark** |
