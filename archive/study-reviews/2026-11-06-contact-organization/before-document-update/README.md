# Embryogenesis in 3D

## Scientific objective

**How much developmental organization can a small set of mathematical rules explain?** This project studies whether activator–inhibitor chemistry, communication between cells, and polarity-dependent mechanics can turn small fluctuations into persistent differences during development from a single zygote.

Three outcomes are evaluated separately: **cell identity differentiation**, **signaling symmetry breaking**, and **geometry/shape symmetry breaking**. A chemical pattern does not by itself establish a cell identity or explain a new tissue axis. The model is generic and dimensionless; it does not reconstruct a particular species or derive living cells, metabolism, or division rules from first principles.

The central scientific finding so far is **conditional collective chemical organization**. Small inherited chemical differences grow into sustained patterns in three qualified developmental histories, without fixed identity labels. Mature-tissue assays show that the opportunity to initiate a pattern differs from the ability to maintain one, and that persistent chemistry and responses remain sensitive to the surrounding network. The fresh-history cohort retains developed chemical contrast through the qualified long maintenance window, including after polarity-associated networks lose their growing uniform-state modes. Frozen endpoint assays now support local coexistence of uniform and patterned states in all three histories under both polarity-associated contexts. Cellwise tracking shows mostly persistent relative chemical roles, with one reproducible role switch; autonomous memory and biological identity remain unestablished.

[Current claims](#current-claims) · [Model](#method-and-mathematical-model) · [Open failures](#open-failures-and-missing-evidence) · [Lab notebook](docs/lab_notebook.md)

New simulation histories, arrays and checkpoints are saved under `/mnt/data4/Documents/Python/embryogenesis-simulation/output`; historical data remain at their original paths. See [data storage](docs/data_storage.md).

## Definitions and interpretation

| Term | Meaning in this study |
| --- | --- |
| Cell | A deformable 3D region with well-mixed intracellular activator and inhibitor. Integer cell/parent IDs track individuals and ancestry, not types. |
| Chemical state | Positive activities $(a_i,b_i)$ in cell $i$. Amounts are $V_i a_i$ and $V_i b_i$; neither chemical is an identity label or an identified gene. |
| Cell attributes | Measured chemical activities, polarity magnitude, cell shape and response to specified perturbations. Activity-derived tension/adhesion are constitutive outputs, not independent evidence of differentiation. |
| Cell identity | A distinguishable, relatively persistent profile of attributes and reproducible responses under declared conditions. Chemical contrast, coloring or clustering alone does not establish identity. No number of identities is prescribed. |
| Differentiation | Lasting differences arising between initially similar cells. Chemical differentiation is a narrower claim than biological identity differentiation, function or commitment. |
| Apical–basal polarity | Local directional organization, represented by $\mathbf p_i$. Its direction selects the modeled apical side and its magnitude, capped at one, measures orientation strength. Zero magnitude has no direction. It is not a tissue axis, molecular apical domain or planar polarity. |
| Context and memory | Context includes neighboring chemistry, contacts, position, volume and exposed cortex. A lasting effect of prior conditions may be maintained collectively; persistence in one context does not establish autonomy. |
| Commitment and inheritance | Retention after a defined change in instructive conditions, and transmission through later divisions, respectively. Neither follows from a parent ID, copied variable or mature-state persistence. |
| Symmetry breaking | Emergence of differences from an initially equivalent configuration. Chemical heterogeneity, local polarity and tissue anisotropy are separate measurements; an imposed cue or cleavage axis must be identified as an input. |

## Method and mathematical model

[Detailed methods diagram and caption](docs/study_methods_diagram.md) · [Editable SVG](docs/images/study-methods-overview.svg) · [PDF](output/pdf/study-methods-overview.pdf)

Each cell has a diffuse shape field $\phi_i(\mathbf x,t)$, chemical activities $(a_i,b_i)$, polarity $\mathbf p_i$, and a target volume $V_i^\star$. Shape fields share a 3D computational box; the tissue boundary changes as cells deform, move and divide.

```mermaid
flowchart LR
    G[Cell geometry and volumes] -->|Contacts and exposed cortex| C[Chemical transport and polarity]
    C -->|Material properties| M[Mechanics and progressive cleavage]
    M -->|Deformation and division| G
    G -->|Dilution and chemical partition| C
```

The research model has **no integrated fate switch or A/B classification**. Initial conditions and perturbations are declared per experiment: a spherical zygote with spatially uniform chemistry, small amount-preserving daughter fluctuations, or explicitly prepared mature states. These preparations answer different questions.

### Deformable cells and mechanical interactions

A phase field is approximately one inside a cell and zero outside. Define

$$
h(\phi)=\phi^2(3-2\phi),\qquad
q(\phi)=\phi^2(1-\phi)^2,\qquad
V_i=\int_\Omega h(\phi_i)\,\mathrm d\mathbf x.
$$

**Occupancy $h$ counts volume smoothly**, with fractional contributions at the diffuse boundary. It has $h(0)=0$, $h(1)=1$ and zero slope at both endpoints, so its volume-restoring force mainly acts at interfaces. **The potential $q$ favors inside/outside values** through equal minima at zero and one. Together with the gradient penalty, it produces a finite-width boundary. These polynomials are modeling choices, not identity probabilities or unique biological laws.

With chemical and polarity-dependent coefficients held fixed during a mechanical update, the baseline energy is

$$
\begin{aligned}
E={}&\sum_i\int_\Omega\gamma_i(\mathbf x)
\left[\frac{\epsilon^2}{2}\lVert\nabla\phi_i\rVert^2+q(\phi_i)\right]\,\mathrm d\mathbf x\\
&+\sum_i\frac{K_V}{2V_i^\star}(V_i-V_i^\star)^2\\
&+\frac R2\sum_{i<j}\int_\Omega\phi_i^2\phi_j^2\,\mathrm d\mathbf x
-\sum_{i<j}A_{ij}\int_\Omega q(\phi_i)q(\phi_j)\,\mathrm d\mathbf x.
\end{aligned}
$$

| Term | Purpose and reason for its form |
| --- | --- |
| Interface cost | The gradient term resists abrupt changes; $q$ resists intermediate phase. Their competition creates a smooth surface with a mechanical cost. |
| Volume penalty | A square penalizes both swelling and shrinkage. Division by $V_i^\star$ makes the restoring force depend on fractional volume error. This is a soft constraint. |
| Overlap repulsion | Positive interior overlap costs energy, resisting cell interpenetration. |
| Interface attraction | The negative boundary-overlap term favors contact, competing with repulsion and surface cost. It does not specify an aggregate shape. |

Here $\epsilon$ controls interface width, $\gamma_i$ the surface-cost coefficient, $K_V$ volume stiffness, $R$ repulsion, and $A_{ij}$ attraction. The sum $i<j$ counts pairs once. “Energy” is an instantaneous mechanical cost, not ATP consumption or a fixed objective minimized throughout development.

Mechanical evolution is overdamped:

$$
\frac{\partial\phi_i}{\partial t}=-\frac{\delta E}{\delta\phi_i}+F_{\mathrm{furrow},i}.
$$

The functional derivative turns local energy changes into shape-restoring forces; mobility is absorbed into the time unit. Active furrow forcing and evolving material properties make the complete model more than passive relaxation. [Force derivation and parameter meanings](docs/model.md#baseline-energy-four-competing-costs).

### Activator–inhibitor signaling on the changing contact graph

Cell contacts provide exchange conductances. With interface shell $s_i=\phi_i(1-\phi_i)$,

$$
W_{ij}=\int_\Omega s_i s_j\,\mathrm d\mathbf x,\qquad
\widehat{\mathcal A}_{ij}=\frac{6\sqrt2}{\epsilon}W_{ij},\qquad
g_{ij}=\frac{\widehat{\mathcal A}_{ij}}{\lVert\mathbf c_j-\mathbf c_i\rVert}.
$$

$W_{ij}$ measures diffuse boundary overlap; its conversion to area is calibrated for complementary flat interfaces. Larger area increases exchange and greater center distance reduces it. Small contacts are removed symmetrically using the protocol's cutoff. This is an approximate geometric closure whose general accuracy remains unresolved.

Let $G=(g_{ij})$, $M=\operatorname{diag}(V_i)$ and $K=\operatorname{diag}(G\mathbf1)-G$. The live chemical operator is

$$
\Delta_V=-M^{-1}K,\qquad
(\Delta_V c)_i=\frac1{V_i}\sum_jg_{ij}(c_j-c_i).
$$

This exchanges equal and opposite amounts, preserves uniform concentration, and conserves volume-weighted amount on frozen geometry. It replaces the historical random-walk chemical operator; conservation alone does not prove continuum accuracy.

Gierer–Meinhardt reactions and moving-volume dilution give

$$
\begin{aligned}
\dot a_i&=\frac{a_i^2}{b_i}-a_i+D_a(\Delta_V a)_i-a_i\frac{\dot V_i}{V_i},\\
\dot b_i&=\beta(a_i^2-b_i)+D_b(\Delta_V b)_i-b_i\frac{\dot V_i}{V_i}.
\end{aligned}
$$

$a_i^2/b_i$ supplies self-amplification opposed by inhibition; $-a_i$ supplies turnover. Activation also produces inhibitor through $\beta a_i^2$, closing the negative feedback loop. $\beta$ sets the inhibitor reaction timescale; $D_a,D_b$ set exchange strengths. Faster inhibitor transport can enable spatial patterning, but the available graph modes determine whether it does. Dilution changes concentration when volume changes without creating chemical amount. Reactions still produce and remove chemicals: the full chemical system is not amount-conserving.

The separate CPU kinetics screen replaces the activator reaction with
$\rho+a^2/[b(1+\kappa a^2)]-a$: $\rho$ supplies basal production and $\kappa$
limits autocatalysis. Both are zero in the historical/live GPU model. These
sensitivity variants are specified in the [frozen assay protocol](docs/kinetics_robustness.md);
changing them also changes the uniform equilibrium and stability calculation.

### Discrete linear stability before 3D simulation

Uniform chemistry has equilibrium $(a,b)=(1,1)$ and reaction Jacobian

$$
J=\begin{pmatrix}1&-1\\2\beta&-\beta\end{pmatrix},\qquad
r_k=\max\operatorname{Re}\operatorname{eig}
\left[J-\lambda_k\operatorname{diag}(D_a,D_b)\right].
$$

$\lambda_k$ are eigenvalues of the symmetric volume-weighted operator $M^{-1/2}KM^{-1/2}$. For $\beta>1$, local uniform kinetics are stable; a diffusion-driven instability additionally requires a supported nonzero mode with $r_k>0$. A continuous instability band may contain no eigenvalue on a small cell graph. Cleavage changes capacities, modes and the time available for growth.

These frozen snapshots analyze chemical initiation near uniformity. They do not establish maintenance of a developed nonlinear pattern or stability of chemistry, polarity and mechanics together. [Transport and stability analysis](docs/live_transport.md).

### Apical–basal polarity and directional mechanics

Activity modulates baseline tension and attraction through a bounded response:

$$
r_i=\tanh(a_i-1),\qquad
\gamma_i^0=\gamma_0(1+c_\gamma r_i),\qquad
A_{ij}=A_0(1+c_A r_i r_j).
$$

The reference value one makes uniform equilibrium chemistry mechanically unbiased; tanh bounds the coefficients. This law has no stored fate, threshold or independent memory.

Let $\mathbf u_i$ be the surface-averaged outward cue from exposed cortex. Polarity evolves as

$$
\dot{\mathbf p}_i=
\alpha\frac{2a_i}{1+a_i}\mathbf u_i
+\eta(\Delta_{\mathrm{orient}}\mathbf p)_i
-(\mu+\lVert\mathbf p_i\rVert^2)\mathbf p_i.
$$

$\alpha$ sets cue response, $\eta$ neighbor orientation averaging, and $\mu$ decay. Activity modulates the cue through a bounded factor; the cubic term limits large polarity. Orientation averaging uses a normalized graph separately from conservative molecular transport. An isolated sphere has no net cue; contacts can establish local polarity even with uniform chemistry.

Directional tension is

$$
\gamma_i(\mathbf x)=\gamma_i^0
\left[1-\chi\mathbf p_i\cdot
\frac{\mathbf x-\mathbf c_i}{\sqrt{\lVert\mathbf x-\mathbf c_i\rVert^2+\epsilon^2}}\right].
$$

Positive $\chi$ lowers the surface-cost coefficient toward the apical side and raises it toward the basal side. It is a constitutive hypothesis, not a resolved polarity-protein mechanism. The mechanical force includes spatial variation in tension. Controls separate activity-dependent tension/adhesion, polarity tension, their combination and baseline mechanics. [Polarity definitions and assumptions](docs/graph_signaling.md#apicalbasal-polarity-and-mechanics).

### Progressive cleavage and numerical method

A prescribed cell-cycle timer initiates division. The spindle follows the longest occupancy-weighted cell axis, with unbiased sampling in nearly degenerate axis subspaces. A smooth contracting-ring surrogate forms an equatorial furrow while retaining the mother field. Abscission waits for elapsed constriction time, a resolved thin neck, small daughter overlap and two connected lobes. Daughter occupancy, target volume and chemical amounts are partitioned conservatively. These are supplied division rules, not a model of spindle machinery or actomyosin biochemistry. [Cleavage model](docs/cytokinesis.md).

Chemical contrast is the across-cell standard deviation of $\log a_i$; its screening threshold is protocol-specific, not an identity definition. Tissue shape is measured from capped aggregate occupancy: the square root of the largest/smallest spatial covariance eigenvalue is one for a sphere and increases with anisotropy. The Gierer–Meinhardt studies generally use sixteen chemical compartments; the separate regulatory-circuit wave experiments reach 64 cells. A finer voxel grid resolves cell shapes, not a many-cell chemical continuum.

The coupled update advances reactions/exchange, polarity, mechanics, volume-induced concentration conversion and division bookkeeping. It is **first-order operator splitting**; second-order frozen chemical substeps do not make the full moving solver second order. Qualified paths retain small phase increments and chemical rounding corrections. PyTorch keeps GPU arrays/matrices resident; custom CUDA computes mechanics, geometry, polarity and furrows. CPU references and independent frozen ODE solvers support numerical checks. [Backend scope](docs/backends.md). A [versioned opt-in optimization](docs/optimized_mature_backend.md) reduces measured mature-step time by 24.4% on the production GPU; its qualification is limited to the tested six-unit, 16-cell constant-adhesion cases.

Representative tested coefficients are $\epsilon=0.085$, $\gamma_0=1$, $K_V=12$, $R=3$, $A_0=4$, $\beta=2$, $D_a=0.02$, $D_b=0.55$, $c_\gamma=0.25$, $c_A=0.35$ and $\chi=0.35$. They are dimensionless, exploratory values; controls, timesteps, grids and observation windows belong to individual frozen protocols, not universal accuracy settings.

**Resource availability is assumed permissive.** Oxygen, nutrient supply, ATP and biomass synthesis are not simulated. Cleavage partitions existing target volume rather than producing tissue growth. Cell-cycle timing, reactions and active mechanics do not respond to resource limitation.

## Current claims

The primary developmental evidence comes from **three fresh-origin histories,
1101–1103**. The mature-reset mechanism studies use **three older histories,
7–9**, reported separately. Cells, branches, source clocks and interventions
are nested measurements, not additional independent histories or population
success probabilities. All claims are conditional on the tested equations,
parameters, preparations and observation windows.

1. **Chemical differences can emerge during development.** In all three fresh
   histories, inherited post-cleavage chemistry develops sustained contrast in
   all four mechanical branches, including feedback off. Polarity is not
   necessary for formation in this cohort. This demonstrates chemical
   organization, not the emergence of biological cell types.
   [Fresh formation](docs/fresh_zygote_formation_assessment.md).
   An exploratory analysis finds that initial chemistry propagated through the
   contact graph predicts later relative roles across held-out histories;
   individual size, exposure and polarity measurements have little predictive
   value in the tested linear models. This does not establish causal selection.
   [Early predictors](docs/cell_role_predictors_assessment.md).
   A separate [fresh regulatory comparison](docs/fresh_regulatory_history1203_assessment.md)
   starts intracellular N/G regulation and finite extracellular ligand transport
   from a homogeneous zygote in three independent histories, 1201–1203.
   All four mechanical conditions form the same endpoint assignments within
   each history: 16:16, 15:17 and 16:16 profiles, respectively, after division reaches
   its 32-cell cap. Polarity reduces contact conductance by about 8.6–9.5% without
   preventing onset. This establishes neither inheritance nor biological
   identity. Individual-cell trajectories qualify only in history 1203's
   material-feedback condition; all dividing mothers remain intermediate.
   A separate [post-pattern division pilot](docs/post_pattern_division_assessment.md)
   in that qualified condition finds both daughters of an N-high mother and
   both daughters of a G-high mother retaining their profiles at the registered
   delayed readouts, with matching thresholds and timesteps. This is conditional
   retention across one division in two selected families from one reused
   history. A separate [sparse-division formation
   pilot](docs/formation_division_assessment.md) finds primary profile
   coexistence beginning and meeting its persistence criterion during two
   staggered divisions, with a birth between those observations. Onset matches
   the no-division control; the stricter profile threshold confirms persistence
   after division ends. Both initial pilots reuse history 1203. A
   [replication in history 1202](docs/formation_division_history1202_assessment.md)
   also passes the primary overlap test, with two N-high and two G-high
   daughters resolving from primary-threshold intermediate mothers. Both
   formation schedules are aligned to known baseline onset; neither changes
   the observed onset relative to no division. Selected-daughter trajectories
   qualify, while whole-tissue individual-cell gates remain failed in both
   formation assays. This supports sparse-division overlap in two existing
   developmental backgrounds, not formation under sustained proliferation,
   a population success rate or autonomous identity. The subsequent
   [whole-generation pilot](docs/whole_generation_memory_recovery_assessment.md)
   and [independent-background replication](docs/whole_generation_history1202_assessment.md)
   extend formation through one division of all 32 starting mothers in histories
   1203 and 1202. Both finish with 64 cells, with formation during active cleavage
   at every declared threshold and both clocks. Endpoints contain 32:32 and
   30:34 N-high/G-high profiles; timing matches no division at the recorded
   resolution. Aggregates become rounder and chemical contact correlation
   increases, including in a post hoc comparison on the same maternal families.
   Individual-cell trajectory gates remain failed because of transient label
   disagreements, so delayed retention stays descriptive. This is one supplied
   generation per history, without established autonomous identity, feedback-
   driven sorting or a new axis. The [interrupted first attempt](docs/whole_generation_formation_assessment.md)
   remains preserved separately.
   A [common-entry feedback-withdrawal comparison](docs/division_feedback_assessment.md)
   and its [history 1203 replication](docs/division_feedback_history1203_assessment.md)
   resolve a contribution of N-dependent tension/adhesion to
   division-associated contact organization. On the same32 maternal families,
   excluding the same original sister relations, division increases Moran I
   by0.27508 with feedback and0.19574 after withdrawal. Their interaction,
   +0.07934 in history 1202, exceeds the registered 0.01 threshold at both clocks;
   history 1203 repeats the positive interaction at +0.05983/+0.06005. Primary onset
   and every endpoint profile assignment agree between ON/OFF; both wave arms
   become rounder. This supports feedback-enhanced contact correlation in two
   existing developmental backgrounds, with individual-trajectory failures retained. It does
   not establish cell sorting, polarity necessity or a new tissue axis.
   A [completed all-cell context challenge](docs/daughter_context_assessment.md)
   exchanges N/G states at opposite-profile sites on the frozen endpoints.
   All 64 daughters and all 32 undivided counterparts retain the transferred
   profile for twelve units while the finite ligand network evolves. Actual
   inputs remain inside the local coexistence range, supporting conditional
   state persistence rather than division-created memory or autonomous
   identity. The earlier moving-trajectory exclusion remains unchanged.
2. **Starting a pattern and keeping it are different problems.** Under the current
   area/distance transport law, fresh patterns
   persist through 240 post-cleavage time units. Polarity/full-feedback branches
   lose their growing frozen-uniform modes in all three histories while retaining
   contrast. Their frozen endpoints support stable uniform and patterned
   outcomes, depending on the start. This is finite-window maintenance and local
   frozen-network coexistence, not stability of the whole moving tissue.
   [Maintenance](docs/fresh_zygote_maintenance_assessment.md),
   [endpoint coexistence](docs/fresh_zygote_endpoint_coexistence_assessment.md).
   A matched membrane-transport screen preserves frozen early formation and
   mature retention, but restores growing modes in history 1103's two
   polarity-associated endpoints. Frozen mature initiation is therefore sensitive to
   the transport assumption.
   [Transport comparison](docs/contact_law_comparison_assessment.md).
   In the selected history 1103 moving comparison, both laws retain inherited
   patterns but neither permits the specified near-uniform probe to form a
   pattern in 240 time units. Membrane transport loses its last growing mode
   at elapsed 40.5, before its matched frozen onset at 137.5. This supports an
   initiation/maintenance distinction during continued mechanics in this
   preparation; it does not isolate passive, polarity or dilution effects.
   Development from a zygote under the alternative law remains untested.
   [Moving transport assessment](docs/moving_contact_law_assessment.md).
3. **Chemical history affects behavior within a surrounding tissue.** Selected
   native and exchanged states respond differently to challenges and adapt to
   context. Late developmental states retain distinct responses after a moving
   wait in early tissue in all three histories. Neighbors also change, so these
   results support coupled-tissue history dependence, not autonomous identity
   or inheritance through division.
   [Native responses](docs/native_development_response_assessment.md),
   [exchange](docs/fresh_cell_response_assessment.md),
   [moving delayed response](docs/moving_delayed_crossed_age_response_assessment.md).
4. **Remodeling chemical contacts can close the opportunity for onset.** In the
   separate mature-reset cohort, preserving initial conductances restores
   formation in all three histories. Polarity-specific suppression occurs in
   only history 9; histories 7/8 fail at both tested polarity settings. These
   reset experiments identify a conductance-mediated contribution and do not
   establish the same initiation failure during uninterrupted fresh development.
   [Conductance intervention](docs/polarity_conductance_controls_assessment.md).
5. **Network organization has kinetic and coupling limits, but can reorganize.**
   With every cell free and basal production rho=0.01, inherited and exchanged
   patterns remain stable in all twelve refined endpoint contexts. Their tracked
   branches end at finite basal-production or coupling thresholds. Withdrawal
   beyond a branch fold usually yields uniform chemistry, but exchanged starts
   reach alternative stable patterns in three contexts within two histories.
   These alternatives pass source-clock and local perturbation checks. A finite-
   network argument nevertheless excludes nonuniform positive steady states at
   sufficiently weak coupling when basal production is positive. Neither result
   establishes autonomous memory or identity inheritance.
   [Full-network assessment](docs/network_continuation_assessment.md),
   [weak-coupling argument](docs/network_weak_coupling.md),
   [earlier held-neighbor kinetics screen](docs/kinetics_robustness_assessment.md).

Older no-carry findings remain **historical, method-specific observations** until
separately revalidated. They are not used to extend the current claims beyond
accepted scopes. The [original-method ledger and precision audit](docs/results_ledger.md)
and [lab notebook](docs/lab_notebook.md) preserve detailed results and failures.
Autonomous biological identity, general multigeneration inheritance and a chemically selected
persistent tissue axis remain unestablished.

## Open failures and missing evidence

1. **General geometric transport closure fails its accuracy screens.** The overlap-to-area/center-distance approximation passes flat orthogonal references but fails tested curved, separated and nonorthogonal contacts. Conservative bookkeeping and voxel refinement do not remove this modeling error. General tissue-continuum interpretation remains unsupported. [Closure tests](docs/geometric_transport.md).
2. **General developmental convergence remains unestablished.** Historical coarse-grid and timestep failures are retained. All twelve matched preparations across fresh histories 1101–1103 pass their registered short-window timestep screens: 0.00046875/0.000234375 for histories 1101/1102, and 0.000234375/0.0001171875 for history 1103. The latter's original coarse spectral failure remains failed; its finer control study is separately accepted. The actual endpoints also pass dt=0.00375/0.001875 through the separately audited 60-unit formation window, physical t=18–78, at grid 120³. The largest reconstructed native-field and dense-spectrum discrepancies are 0.01891% and 0.10018%, within unchanged 1% gates. Five sampled contact-support mismatches remain visible. These comparisons do not establish an asymptotic convergence order or qualify other histories, spatial resolutions or horizons. The separately audited t=78–258 continuation also passes all twelve timestep comparisons, with maximum native-field/spectral discrepancies of 0.00084%/0.09969% and two retained contact-support mismatches. Together these windows cover 240 elapsed post-cleavage units, while general spatial/temporal convergence and individual-cell identity remain unestablished. [Maintenance acceptance](docs/fresh_zygote_maintenance_assessment.md). A finer shape grid does not add chemical compartments. [Retained fresh-zygote failure](docs/fresh_zygote_pilot_assessment.md), [scoped matched-control acceptance](docs/fresh_zygote_control_completion_assessment.md), [formation acceptance](docs/fresh_zygote_formation_assessment.md), [retained refinement failures](docs/repeated_development_gpu_assessment.md), [earlier spatial/time qualification](docs/development_control_qualification_assessment.md).
3. **Older no-carry measurements are not retroactively accepted.** Original-method timing, response amplitudes and spectral trajectories require their own correction-aware rederivation. Later passes apply only to their tested windows and preparations. [Claim/dependency audit](docs/results_ledger.md#phase-update-precision-audit).
4. **The initiation mechanism is not fully isolated.** Conductance interventions identify a contribution; necessity across fresh histories and parameters, chemical modulation of polarity versus geometric cues, and complete coupled stability remain unestablished. [Mechanistic limits](docs/polarity_conductance_controls_assessment.md).
5. **Identity requires further behavioral and developmental evidence.** Native developmental states now show distinct responses in selected cells from three histories, with a coarse temporal comparison now supporting stronger short-window distinctions at t78/t258 than t18. Exact onset and prevalence remain unmeasured. Persistence and context sensitivity do not establish autonomous memory, commitment, general multigeneration inheritance or distinct biological function. The [frozen population assay](docs/population_regulation_assessment.md) retains chemical contrast but finds no composition recovery after selected high/low cell removals in three mature histories, at either zero or positive basal production. Some high-cell additions compensate only in history 1101 under the declared graph-attachment rule. Reliable population regulation, larger independent cohorts and biological calibration remain missing.
6. **Activator–inhibitor-specific shape organization is unproven.** Cleavage and packing produce anisotropy, including in controls. The [completed moving-mechanics comparison](docs/moving_mechanics_assessment.md) tests activity-dependent adhesion, polarity and their combination on three mature histories for sixty time units. Adhesion makes conductance-weighted Moran's I less negative, but no history passes the sorting or additional-shape screen. The largest final axis-ratio excess over passive is 0.0071, below the required 0.05. One reproducible threshold-defined contact loss occurs without a gained contact. Chemical heterogeneity persists, so chemical organization and contact remodeling do not establish large spatial organization at these settings. Other parameters, developmental interventions and inheritance remain untested. [Historical shape controls](docs/shape_persistence.md).
7. **Cavitation and metabolism are absent.** Geometric gaps do not model a blastocoel. Cavitation would require solute/water transport, barrier permeability and pressure coupled to mechanics; resource limitation would require additional metabolic balances.

8. **Development under modified kinetics remains untested.** Two full-network
   frozen parameter slices now pass continuation and selected integration checks;
   they do not validate formation during cleavage, moving mechanical feedback
   under basal production, full-network saturation, or every attractor and basin.
   [Scope of the accepted kinetics result](docs/network_continuation_assessment.md).

   A separate [intracellular regulatory comparator](docs/regulatory_comparator_assessment.md)
   produces contrasting expression profiles and some early population
   compensation, but recovery depends on the signal-sensing rule and the
   profiles can reverse under opposing input. The
   [extracellular-removal control](docs/retained_space_assessment.md) shows that
   earlier mature recovery under broader transport depends on deleting the
   extracellular compartments along with cells. Retaining the space removes
   that recovery; early recovery remains conditional on history and timing.
   Continuous expression distributions can change substantially while high/low
   counts remain unchanged. Residual extracellular signal also selects different
   locally stable endpoints in some early contexts. The matched
   [mechanism controls](docs/extracellular_mechanism_assessment.md) separate
   clearance from transport routes: switching off decay in empty spaces restores
   selected mature recoveries in history 1101, whereas indirect routes alone
   remove the recoveries in history 1103. Thus neither a universal clearance-only
   explanation nor general proportion regulation follows. Separate
   [extracellular degradation and cellular uptake terms](docs/extracellular_clearance.md)
   now expose an identification limit: different loss splits give exactly the
   same intact frozen-tissue equations. The [intermediate-split controls](docs/clearance_split_assessment.md)
   substantially restrict removal-induced recovery, so the split must remain
   explicit model uncertainty. A separate [amount-based kernel](docs/extracellular_amount_assessment.md)
   now reproduces the frozen equations and conserves ligand through prescribed
   volume changes, remapping and division. A [recorded 16-to-32 geometry replay](docs/extracellular_geometry_replay_assessment.md)
   preserves those budgets but fails patterned-start timestep and snapshot-spacing
   screens. Its [event-resolved follow-up](docs/extracellular_geometry_refinement_assessment.md)
   passes the registered numerical checks on one reused history: near-uniform
   chemistry develops contrasting profiles, and all 32 daughters from the
   patterned start retain their maternal N/G profile class over twelve units.
   This is an offline replay on prescribed division geometry; it does not test
   regulatory feedback onto mechanics or validate physical extracellular routes.
   An [independent amount-reference audit](docs/online_amount_reference_review.md)
   now qualifies the online chemistry over this same twelve-unit division
   window: both near-uniform and patterned preparations pass, with matching
   formation and maternal-profile retention outcomes. Agreement holds between
   two solvers and the separate concentration formulation. The earlier
   [reference-method failures](docs/online_reference_check_review.md) remain
   preserved; this bounded numerical acceptance does not establish regulatory
   feedback onto mechanics or physical extracellular accuracy.
   The subsequent [regulatory-mechanics comparison](docs/regulatory_mechanics_review.md)
   passes twelve GPU paths, six timestep pairs and independent chemistry checks
   over the same division window. Continuous N-dependent tension/adhesion changes
   contact organization even after excluding sister contacts, but endpoint
   profile assignments are identical across feedback/polarity controls:
   near-uniform starts yield 16 N-high/16 G-high cells, and all 32 patterned-start
   daughters retain their maternal profile. Family-level association remains
   alternating and all branches become less elongated; sorting and an additional
   tissue axis are not established. This opt-in regulatory model still uses one
   mature starting history and phenomenological coupling. It does not establish
   autonomous identity, development from a zygote under these equations or
   physical extracellular accuracy. Prior numerical exclusions remain explicit.

   The [completed daughter-response comparison](docs/daughter_response_final_review.md)
   separates retained expression profiles from behavior. Transferred daughter
   profiles persist, while the selected undivided mother's transferred high-N
   state relaxes to an intermediate, threshold-sensitive profile. All primary
   ligand-pulse response differences remain below the registered 0.01 criterion.
   This supports developmental-context dependence in one reused history; it
   does not isolate division as the cause or establish autonomous cell identity.

   A [common-ligand-input control](docs/common_ligand_assessment.md) separates
   initial intracellular state from extracellular signaling: the same imposed
   ligand history supports distinct N/G trajectories from contrasting starts
   through twelve units. With the initial state fixed, replacing mother-derived
   by daughter-derived input reproduces the selected recipient's intermediate
   versus N-high endpoint at the primary threshold. Both intracellular state
   and signal history contribute; the effect of changing input depends on the
   recipient context. This remains one reused history and externally supplied
   signaling, not ligand-independent identity or proof of stable attractors.

## Reading and reproduction

| Purpose | Entry point |
| --- | --- |
| Equations, derivations, parameter meanings and literature motivations | [Detailed model](docs/model.md) |
| Run status, dated observations and report catalog | [Lab notebook](docs/lab_notebook.md) |
| Audited claims, histories, source hashes and retained failures | [Results ledger](docs/results_ledger.md) |
| Priorities and experimental decision rules | [Research plan](docs/plan.md) |
| Installation, demonstrations, checkpoints and scientific reproduction | [Running the project](docs/running.md) |
| Research draft and build/evidence notes | [Manuscript](manuscript/introduction_methods.md), [manuscript guide](manuscript/README.md) |

The README changes when the model, supported claims or open failures change. Launches, progress checks, runtimes, storage operations and interim results belong in the lab notebook. Protocols and numerical acceptance determine scientific claims; completion status and visual resemblance do not.
