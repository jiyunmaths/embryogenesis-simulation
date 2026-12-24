# Review: six-stage test plan for the preimplantation mouse blastocyst

**30 November 2026 (~20:20 EST).** Critical review of [blastocyst_test_plan.md](../docs/blastocyst_test_plan.md), including a direct read-only topology check of the archived `history 1307` 64-cell geometry (`zygote-to-tissue-v2/zero/latest.npz` at `t = 27.0`) and [zygote-tension-belt-v1](/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/zygote-tension-belt-v1/assignments.json). No simulation or protocol files were modified.

---

## Overall assessment

[blastocyst_test_plan.md](../docs/blastocyst_test_plan.md) is a strong, well-sequenced plan that directly resolves the project's geometry bottleneck. With `zygote-to-tissue-v2` (combined scalar tension `cg = 0.25` + homophilic adhesion `ca = 0.35`, yielding `≤ 0.0045` excess tissue ratio despite `32–35%` contact-matrix change) and `zygote-tension-belt-v1` (imposed belts yielding `0.187%` / `0.220%` forced extension that collapsed to `-0.0004` / `+0.0030` percentage points over controls after release), continuing to chase a `1.20` exterior elongation ratio under isotropic scalar mechanics is no longer productive. Pivoting the primary shape objective to **off-center blastocoel coarsening inside a nearly round exterior** aligns both with mouse biology ([Dumortier et al., 2019](https://pubmed.ncbi.nlm.nih.gov/31371608/)) and with a genuine physical instability (hydraulic coarsening) that can be biased by interfacial mechanics.

The plan already incorporates the project's strongest methodological habits: resolution-matched resampling between movies and simulations, keeping non-cavitating embryos in the denominator, separating bath drainage from inter-pocket coarsening, flagging the diffuse contact estimator's gap leakage ([contact_reconstruction_assessment.md](../docs/contact_reconstruction_assessment.md)), keeping TE/ICM distinct from NANOG/GATA6, and freezing calibration vs. held-out splits before scoring.

Six concrete technical and design gaps should be tightened before execution begins.

---

## 1. Undecided 3D geometric representation between Stages 2, 3, and 4

* **The tension:** [Stage 3](../docs/blastocyst_test_plan.md#L34-L38) requires explicitly distinguishing *cell–cell contact*, *cell–fluid surface*, and *exterior medium*, removing direct contact area from the chemical transport graph when a gap opens, checking pressure work against surface energy, and verifying contact initiation under spatial and temporal refinement. Yet [Stage 4](../docs/blastocyst_test_plan.md#L40-L44) initializes from `history 1307`'s **`120³` diffuse phase-field geometry** (`interface_width = 0.085`), where 64-cell radii are already `4–5` voxels—leaving insufficient resolution for dozens of sub-cell microlumens and inheriting the diffuse overlap estimator's gap leakage. Conversely, the repository's sharp-interface vertex/surface-mesh stack (`embryo/vertex_doublet.py`, `embryo/contact_dynamics.py`) currently covers doublets/small clusters rather than a 64-cell dividing tissue.
* **Concrete fixes:**
  1. **Declare the Stage 3–4 representation upfront** before building: either (a) a **sharp-interface 3D surface/vertex foam** (cleanest for explicit interfaces and gap cutoff, requiring a well-defined conversion from `history 1307` and 64-cell topology changes), or (b) a **hybrid sub-grid hydraulic contact network coupled to macroscopic fluid phase field(s)** once a pocket grows past a resolvable radius floor.
  2. **Insert a fast Stage 2.5 (graph-hydraulics gate on `1301–1307`):** Before building 3D deformable fracture mechanics, run the Stage 2 water/solute/Laplace hydraulic network on the saved 64-cell interior contact graphs of `history 1307` (and `1301–1306`). This tests coarsening, leakage sensitivity, and identity-biased cavity positioning on CPU in days rather than weeks.

---

## 2. Stage 1: False-positive trap in the `80%` dominance rule and public-data feasibility

* **Where:** [Stage 1](../docs/blastocyst_test_plan.md#L7-L13).
* **Dominance rule false positive:** Defining a cavity as dominant *"when it contains at least 80% of resolved lumen volume for three consecutive observations"* will **falsely trigger on the very first single nascent microlumen** that appears above the resolution floor (`1` pocket = `100%` of total resolved lumen volume).
  * **Fix:** Pair the `≥ 80%` share requirement with a **minimum total cavity-volume fraction** ($V_{\text{total}} / V_{\text{envelope}} \ge f_{\min}$, calibrated from early-blastocyst controls) **or** require that resolved pocket count has peaked at `≥ 2` before consolidating to one dominant cavity.
* **Public raw-data availability risk:** Public deposits for Dumortier et al. (2019), Zenker et al. (2018), Chan et al. (2019), and Ryan et al. (2019) frequently contain 2D slices, compressed movies, or summary spreadsheets rather than full 3D z-stacks with embryo-linked chimera side labels and independent ICM markers.
  * **Fix:** Make a **raw-data usability go/no-go check** the first deliverable inside Stage 1 so you know immediately whether Stage 5's preferred chimera target is publicly verifiable at the embryo level or should default straight to a held-out pressure/inflation perturbation (e.g., Chan et al., 2019).

---

## 3. Stage 2: Missing inter-pocket solute law and the osmotic coarsening-arrest regime

* **Where:** [Stage 2](../docs/blastocyst_test_plan.md#L15-L32).
* **Two missing pieces in the CPU verification suite:**
  1. **Channel solute flux law:** The transmembrane flux $Q = A L_p [(\Pi_{\text{pocket}} - \Pi_{\text{bath}}) - (p_{\text{pocket}} - p_{\text{bath}})]$ is explicit, but the connecting channel's solute transport law is not yet written down (pure upwind advection $J_s = c_{\text{upwind}} Q_{\text{ch}}$, diffusive exchange $D_s \Delta c$, or nonzero reflection $\sigma > 0$). Any substantial solute reflection concentrates osmolyte in the shrinking pocket and arrests coarsening.
  2. **Open-to-bath + active-pumping competition:** Row 4 tests two pockets *closed to the bath* at equal concentration. In the actual biological regime (pump ON + transmembrane bath exchange $L_p > 0$), osmotic equilibration across the membrane competes against inter-pocket hydraulic exchange and can **arrest coarsening into multiple equal-sized pockets** unless channel hydraulic conductance exceeds osmotic screening (Le Verge-Serandour & Turlier / Dumortier et al., 2019).
* **Concrete fix:** Explicitly state the channel water and solute transport equations in Stage 2, and add a **5th CPU test row** (*two connected pockets, pump ON, transmembrane bath exchange ON*) demonstrating both coarsening (high channel conductance) and arrested multi-pocket coexistence (strong osmotic screening).

---

## 4. Stage 3 & Stage 4: Nucleation singularity and direct check of `history 1307`'s interior

### Stage 3 fracture/initiation criterion
* At $R \to 0$, Laplace pressure $2\gamma/R \to \infty$, so a perfectly apposed zero-volume interface cannot open smoothly without specifying an **explicit nucleation length scale $\ell_0$ or critical fracture pressure $p_c$** balancing interface adhesion energy $W_{\text{adh}}$. Without a mesh-independent fracture criterion, grid noise controls which contact opens first and spatial refinement will not converge.

### Direct topology audit of `history 1307` (`t = 27.0`, 64 cells) for Stage 4
Inspecting `zygote-to-tissue-v2/zero/latest.npz` and `zygote-tension-belt-v1/assignments.json` directly answers Stage 4's first feasibility question (*"First measure whether [history 1307] encloses an interior that can retain fluid"*):

| Readout on `history 1307` (`t = 27.0`, 64 cells) | Measured value | Implication for Stage 4 |
|---|---:|---|
| Connected void components (`occ < 0.5`) / internal void voxels | `1` / `0` | Compact cluster with no preexisting enclosed void |
| Cells with `0` voxels of `φ ≥ 0.5` touching connected exterior bath | **`15 / 64` (`23.4%`)** | Realistic ICM-scale enclosed interior (`r = 8.3–28.1` voxels; `4` sit near `27.5–28.1` under a thin cap) |
| Cells touching exterior bath through `≤ 10` voxels (`1–6` voxels) | `11` additional (`26 / 64` total) | Surface pinholes confirm that an explicit outer tight-junction seal is essential to prevent venting |
| Diffuse `exposure` proxy from `zygote-tension-belt-v1` (`min / med / max`) | `615.2 / 778.9 / 865.8` (`0 / 64` near `0`) | **Do not use the diffuse exposure proxy for outer vs. inner classification**—interstitial diffuse gaps make buried cells look exposed |

* **Additional Stage 4 expectation:** In a sealed 64-cell cluster with uniform mechanics and no favored side, a **centered** dominant cavity is a physically plausible baseline; off-center localization in Dumortier et al. (2019) depends on TE–ICM mechanical contrast. Treating a centered uniform-mechanics baseline as an informative control—rather than an unexpected failure—keeps Stage 4 aligned with Stages 5 and 6.

---

## 5. Stage 5: Anchoring the perturbation mapping and tightening statistical power

* **Where:** [Stage 5](../docs/blastocyst_test_plan.md#L46-L50).
* **Anchor the tension ratio independently:** Mapping a unilateral genetic/pharmacological manipulation (e.g., *Myh9*-KO chimera in Dumortier et al., 2019) to a dimensionless cortical-tension ratio $\gamma_{\text{mut}}/\gamma_{\text{wt}}$ must not become a free tuning knob (the same identifiability pitfall encountered in the `stage_response` observation bridge). Anchor the perturbation range directly to published micropipette-aspiration tension measurements before running.
* **Complement binomial chimera fractions with continuous curves:** Typical chimera cohorts have small sample sizes (`N ≈ 10–25`), giving wide binomial confidence intervals (`±15–20` percentage points). Pairing the chimera side-bias prediction with a **continuous held-out perturbation curve** (such as pressure–volume scaling under osmotic or contractility perturbation from [Chan et al., 2019](https://www.nature.com/articles/s41586-019-1309-x)) yields much sharper discrimination between competing hydraulic models.

---

## 6. Stage 6: Reconciling TE/ICM restriction with the existing whole-embryo `N/G` circuit

* **Where:** [Stage 6](../docs/blastocyst_test_plan.md#L52-L56).
* **Define the TE vs. ICM domain of the `N/G` circuit upfront:** Stage 4 rightly states that *"NANOG-high and GATA6-high are candidate ICM marker profiles. Neither assigns trophectoderm identity."* However, in all existing fresh-zygote runs (`1301–1307`), **all 64 cells** run the `N/G` circuit from first cleavage. If Stage 6 assigns outer exposed cells to a pumping/sealing TE layer and restricts `N/G` to the `~15` enclosed ICM cells:
  1. **Re-check `N/G` emergence on the smaller ICM subgraph:** Earlier emergence and zero-cue volume-dilution results operated across the full 32–64-cell network; `N/G` symmetry breaking on an `~15`-cell interior subset (with TE boundary conditions) will need explicit verification.
  2. **Separate the two causal arrows clearly:** In mouse embryos, **TE vs. ICM** contractility contrast primarily steers *cavity position* (Dumortier et al., 2019), whereas the **cavity → ICM** arrow (lumen expansion and luminal FGF4 driving PrE specification and lumen-facing GATA6 enrichment; [Ryan et al., 2019](https://pubmed.ncbi.nlm.nih.gov/31735667/)) is the primary link to `N/G`. Ensure Stage 6 scores both directions without expecting inner-only `N/G` mechanics alone to dominate outer TE mechanics.
* **Keep the open empirical `N/G` benchmark status explicit:** Adding a luminal ligand pool in Stage 6 creates a compelling bridge to Ryan et al. (2019) and could revisit the shared-ligand vs. local-transport gap noted in [README.md](../README.md#L14), while the current noise-free, fast-`GATA6` ($\tau_G = 0.1$) circuit still carries the unresolved mouse MEK-inhibition benchmark mismatches in [plan.md](../docs/plan.md).

---

## Summary checklist of recommended edits to `blastocyst_test_plan.md`

1. **Stage 1:** Add a minimum total lumen-volume fraction (or post-peak pocket-count drop) to the `≥ 80%` dominance criterion, and add an upfront public-data usability go/no-go check before locking Stage 5's preferred chimera target.
2. **Stage 2:** Specify the inter-pocket channel solute flux law and add a 5th CPU test with **pump ON + transmembrane bath exchange ON** to bracket coarsening vs. osmotic arrest.
3. **Stage 2 → 3 bridge:** Declare the 3D geometric representation for Stages 3–4 upfront, insert a fast **Stage 2.5 contact-network hydraulics gate** on `1301–1307`, and define a mesh-independent contact-fracture/nucleation threshold in Stage 3.
4. **Stage 4:** Specify **connected-exterior-bath topology** (not the diffuse exposure proxy) for outer vs. inner cell classification on `history 1307` (`15/64` truly enclosed cells, plus `11` pinhole-touching cells requiring outer sealing).
5. **Stages 5–6:** Anchor Stage 5's unilateral perturbation ratio to published micropipette-aspiration ratios (paired with a continuous pressure–volume curve where available), and specify whether Stage 6 restricts the `N/G` circuit to enclosed ICM cells once TE sealing is introduced.
