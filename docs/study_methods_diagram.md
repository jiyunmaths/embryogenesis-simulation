# Methods diagram: chemical organization in a changing 3D embryo

**Method snapshot: 25 October 2026.** This figure describes methods and registered interventions, not the completion status or results of an active simulation.

![Methods overview showing development, the coupled model, experimental comparisons, the moving crossed-age challenge and numerical validation.](images/study-methods-overview.png)

[Editable vector figure](images/study-methods-overview.svg) | [Print-ready PDF](../output/pdf/study-methods-overview.pdf) | [Reproducible generator](figures/study_methods_overview.py) | [Source and export hashes](images/study-methods-overview.json)

## Figure caption

**Methods for testing initiation, maintenance and network-supported chemical behavior.** The diagram links a generic developmental model to interventions that challenge its explanations. Cells and arrows are schematic, not measured simulation output; colors identify mechanisms rather than cell types. Quantities use uncalibrated model units. No number of cell identities is prescribed.

**A. Development and representation.** A smooth spherical zygote starts with unit activator and inhibitor activity and zero polarity. Each cell has a three-dimensional diffuse shape field, two well-mixed regulators and an apical-basal polarity vector. A longest-axis spindle, progressive contractile-ring forcing and neck/overlap-gated abscission provide cleavage; daughter inheritance preserves regulator amounts and records lineage. Small inherited chemical perturbations seed differences. Cycle timing, division forcing and the sixteen-cell cap are supplied experimental rules. Cleavage partitions existing target volume; there is no biomass growth between divisions.

The timeline shown is the fresh-history cohort 1101–1103: development through physical t=18, a formation window from t=18 to 78, then maintenance from t=78 to 258. The windows use separately qualified numerical clocks; they are not one uniform-timestep trajectory. In this project, a **mature-tissue assay means a post-cleavage preparation with no further division or target-volume changes**. It does not mean biological maturity, chemical equilibrium or an already developed pattern: t=18 preparations still have small inherited chemical differences. [Developmental methods](attribute_development.md), [cytokinesis](cytokinesis.md), [formation](fresh_zygote_formation_assessment.md), [maintenance](fresh_zygote_maintenance_assessment.md).

**B. Coupled physical and chemical model.** Geometry determines measured volumes, approximate contact areas and exposure cues. The occupancy function h counts volume smoothly; the quartic potential q favors inside/outside phases while the gradient penalty supports a diffuse interface. If the diffuse shell is s_i=φ_i(1−φ_i), its pair overlap W_ij estimates contact area using a flat-interface calibration:

$$
W_{ij}=\int_\Omega s_i s_j\,\mathrm dV,\qquad
\widehat{\mathcal A}_{ij}=\frac{6\sqrt{2}}{\epsilon}W_{ij},\qquad
g_{ij}=\frac{\widehat{\mathcal A}_{ij}}{\ell_{ij}}.
$$

Here ell is the center separation; thresholds and regularization are specified in the transport implementation. The area/distance construction is a geometric approximation, not a resolved extracellular diffusion field. Symmetric conductances and measured cell capacities define conservative exchange. Transport alone conserves the sum of cell amounts; reactions produce and consume regulators. Free surfaces do not exchange these chemicals with an external medium in the live model.

Activator self-production induces inhibitor production, while inhibitor suppresses activator production. Activity can change tension and adhesion continuously; polarity makes tension directional. Each experiment selects which material-response routes are enabled. In particular, the latest panel-D branch has activity-dependent tension and adhesion disabled but polarity-dependent tension enabled. Activator activity still modulates polarity production. Polarity also responds at uniform chemistry to asymmetric exposed cortex, so a polarity-mechanics effect need not be caused by chemical contrast. The normalized neighbor operator averages orientations only; chemical transport uses the conservative volume-weighted operator.

The energy shorthand defines adhesion as a positive attraction magnitude:

$$
E=E_{\mathrm{interface}}+E_{\mathrm{volume}}+E_{\mathrm{overlap}}-E_{\mathrm{adhesion}}.
$$

Interface cost combines gradient and double-well terms; volume cost penalizes departure from target volume; overlap cost discourages interpenetration; adhesion rewards diffuse-interface contact. Coefficients are held fixed while evaluating the variational force. Overdamped shape relaxation, plus furrow forcing during cleavage, changes volumes, exposure and contacts. The updated geometry changes subsequent transport, and concentration is rescaled by the old-to-new volume ratio to preserve chemical amount during volume change. The dilution terms shown in the continuous equations are implemented by that rescaling, not added a second time. This is not a fluid momentum solver or a globally passive system. [Annotated equations](model.md), [transport](live_transport.md), [polarity](graph_signaling.md#apicalbasal-polarity-and-mechanics).

For the frozen near-uniform growth screen, the local reaction Jacobian at unit chemistry is

$$
J=\begin{pmatrix}1&-1\\2\beta&-\beta\end{pmatrix}.
$$

The symmetric capacity-weighted operator supplies discrete spatial eigenvalues. Each mode is tested using the largest real part of the eigenvalues of J−λ_k diag(D_a,D_b). A finite graph may have no eigenvalue inside the unstable band even when that band exists. This predicts early small-perturbation growth on a frozen graph, not nonlinear persistence or stability of a moving system. Continued mechanics can remodel contacts even when selected chemical-feedback routes are disabled; component controls are needed to attribute the cause.

**C. Experimental comparisons and outcomes.** Native development, near-uniform restarts and developed starts distinguish formation from maintenance. Feedback-off, tension-plus-adhesion, polarity-tension and full-coupling contexts separate mechanical routes. A mature restart changes chemistry on an already shaped tissue and can induce relaxation; it is distinct from uninterrupted development. Preserving conductances or removing dilution tests proposed routes of suppression. Parameter screens vary diffusivity ratios and polarity contrast before selected moving confirmations.

Cellwise tracking measures relative chemical roles without imposing types. State transfers retain recipient position, shape, polarity and lineage. A concentration copy is an external chemical intervention; a conservative exchange is a different preparation. Neither physically relocates a cell. Isolation, clamped neighbors, finite evolving neighbors and older shared-reservoir assays test different kinds of environmental support. **Frozen geometry does not imply frozen neighbor chemistry.** A finite reactive reservoir is not a nutrient supply. Abrupt and gradual coupling withdrawal test dependence on communication. [Persistence](fresh_cell_persistence_assessment.md), [exchange](fresh_cell_exchange_assessment.md), [crossed contexts](fresh_crossed_context_assessment.md), [finite neighbors](fresh_finite_neighbors_assessment.md), [shared reservoir](attribute_finite_reservoir.md).

Perturbation assays compare each pulsed trajectory with its own continuing control. Crossed-age transfers ask whether responses depend on prior chemical state in a recipient environment of another developmental age. Chemical dispersion, cellwise persistence, pulse responses, supported modes and geometric anisotropy remain separate measurements. Frozen endpoint coexistence establishes tested local chemical basins, not global attractor stability. [Native developmental response](native_development_response_assessment.md), [frozen delayed challenge](delayed_crossed_age_response_assessment.md).

**D. Moving crossed-age transfer–wait–challenge design.** In each existing history 1101–1103, states sampled from low/high donors at t=78 are copied into the same high-recipient cell in the t=18 environment, and the corresponding t=18 donor states are copied into the t=78 environment. The labels track retrospectively selected cells, not identities assigned by the model. Only target chemical concentrations and their numerical compensation terms are transferred; recipient physics and nontarget chemistry are retained. All sixteen cells' chemistry evolves, with no clamped reservoir or further division. The two crossed directions alone cannot estimate separate donor-age, environment-age and interaction effects; that would require same-age arms too.

Twenty-four accepted six-unit unpulsed prefixes are reused. Twenty-four new eighteen-unit continuations complete a 24-unit moving wait. Each clock retains its own complete endpoint. After all waits pass, a common absolute activator dose per history is fixed before challenges: the smaller of the accepted frozen dose and 9% of the minimum target activator amount across the four preparations, both clocks, and both original-transfer and post-wait states. The safety margin is below the hard 10% bound. The recorded dose is not tuned to response outcomes.

There are 72 new delayed paths (own control and positive/negative challenges) and 48 matched-dose immediate pulse paths. The immediate controls are reused. Thus **144 new moving paths are nested within three existing developmental histories**; paths, signs, preparations and numerical clocks do not add independent replication. Each challenge lasts six model-time units. For target cell i and species c, the response is

$$
R_{i,c}(\tau)=\frac{V_i^{\mathrm{pulse}}(\tau)c_i^{\mathrm{pulse}}(\tau)-V_i^{\mathrm{control}}(\tau)c_i^{\mathrm{control}}(\tau)}{|Q|}.
$$

The response difference between high- and low-donor preparations is summarized by its time-integrated RMS. The resolution threshold is max(0.01, five times the RMS contrast discrepancy between clocks); both clocks must agree on classification, with maximum normalized waveform discrepancy at most 0.01. Frozen comparisons are recomputed at the same registered doses. Retention would support coupled-tissue history dependence, not isolate target-cell memory or establish autonomous identity. This panel reports the prospective method, not acceptance of ongoing results. [Full protocol](moving_delayed_crossed_age_response.md).

**E. Computation and validation.** Qualified developmental GPU calculations are checked against CPU references; the optimized post-cleavage backend combines resident PyTorch arrays/matrix operations with custom CUDA mechanics, geometry and polarity. Frozen chemical assays use CPU ODE solvers. Visible phase fields are float32 with float64 update carry; chemical states retain float64 compensation through integration, dilution and checkpoints. These numerical corrections are not biological memory. Chemistry uses positivity-restricted SSP-RK2 substeps; complete moving coupling remains first-order splitting.

Actual-start CPU/GPU comparisons, frozen DOP853/Radau references, timestep comparisons, exact restore/replay, physical-quality gates and independent saved-array audits address different numerical questions. The latest protocol additionally requires an independently implemented BDF response audit before scientific acceptance. Protocol/input/source hashes and lossless full-state checkpoints preserve provenance. Passing these checks does not establish general geometric transport accuracy, universal developmental behavior or cell identity. [Backend scope](backends.md), [compensated chemistry](compensated_chemistry.md), [checkpoint validation](checkpoint_io_assessment.md).

## Symbol key and panel-D settings

These values describe the registered moving crossed-age assay. Other experiments deliberately change parameters or use historical methods; report those settings separately.

| Symbol | Meaning | Panel-D setting |
|---|---|---|
| $a_i,b_i$ | Reduced activator/inhibitor activities; neither is a named gene or identity | Positive continuous variables |
| $\phi_i$ | Spatial indicator, near one inside and zero outside | $120^3$ voxel grid; box half-width 2.24 |
| $\epsilon$ | Diffuse-interface length, distinct from voxel spacing | 0.085 |
| $V_i,V_i^\star$ | Measured and target volumes | Measured volumes evolve; targets are fixed in this assay |
| $\widehat{\mathcal A}_{ij},\ell_{ij},g_{ij}$ | Approximate area, center separation, area/distance conductance | Flat-interface shell-overlap calibration |
| $M,K,\Delta_V$ | Capacity matrix, conductance Laplacian, concentration exchange operator | Conservative volume-weighted transport |
| $D_a,D_b$ | Activator/inhibitor diffusivities | 0.02, 0.55; ratio 27.5 |
| $\beta$ | Relative inhibitor production/turnover rate | 2 |
| $\mathbf p_i,\mathbf u_i$ | Apical-basal polarity and free-cortex exposure cue | Direction and magnitude evolve; polarity magnitude is capped at one |
| $\alpha,\eta,\mu$ | Polarity production, orientation alignment, linear decay | 1, 0.25, 0.5 |
| $\gamma_0,K_V,R,A_0$ | Baseline interface, volume-restoring, overlap, adhesion coefficients | 1, 12, 3, 4 |
| $c_\gamma,c_A,\chi$ | Activity-dependent tension, adhesion, directional polarity contrast | **0, 0, 0.35** in this polarity-associated branch |
| $\Delta t$ | Full moving-system timestep | **0.001875 and 0.0009375** |

The scalar q(φ) is an interface potential; the vector u_i is an exposure cue. Adhesion coefficient A_ij differs from geometric area. The radial direction in the tension law is regularized using sqrt(distance² + epsilon²). Reactions create and consume amounts: conservation applies to exchange, dilution and explicitly conservative interventions, not the whole reacting system.

Nutrients, oxygen and energy are assumed permissive; metabolism, biomass growth and pressurized cavity formation are absent. A maintained chemical profile is a candidate attribute pattern. Biological identity requires additional behavioral and context evidence, and an inheritance claim requires subsequent divisions. These post-cleavage assays do not test that inheritance.

## Regenerate the exports

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
/home/sji/miniforge3/envs/deeplearning/bin/python docs/figures/study_methods_overview.py
```

The generator checks text bounds and records source/export hashes. It uses CPU plotting only and does not read, write or restart scientific trajectories. The PDF is checked after rendering with Poppler. The previous figure and source are preserved in [the October 25 snapshot](../archive/study-document-snapshots/2026-10-25-before-methods-diagram-update/manifest.json).
