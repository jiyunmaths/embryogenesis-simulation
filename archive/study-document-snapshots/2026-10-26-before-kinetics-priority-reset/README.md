# Embryogenesis in 3D

## Scientific objective

**How much developmental organization can a small set of mathematical rules explain?** This project studies whether activator–inhibitor chemistry, communication between cells, and polarity-dependent mechanics can turn small fluctuations into persistent differences during development from a single zygote.

Three outcomes are evaluated separately: **cell identity differentiation**, **signaling symmetry breaking**, and **geometry/shape symmetry breaking**. A chemical pattern does not by itself establish a cell identity or explain a new tissue axis. The model is generic and dimensionless; it does not reconstruct a particular species or derive living cells, metabolism, or division rules from first principles.

The central scientific finding so far is **conditional collective chemical organization**. Small inherited chemical differences grow into sustained patterns in three qualified developmental histories, without fixed identity labels. Mature-tissue assays show that the opportunity to initiate a pattern differs from the ability to maintain one, and that persistent chemistry and responses remain sensitive to the surrounding network. The fresh-history cohort retains developed chemical contrast through the qualified long maintenance window, including after polarity-associated networks lose their growing uniform-state modes. Frozen endpoint assays now support local coexistence of uniform and patterned states in all three histories under both polarity-associated contexts. Cellwise tracking shows mostly persistent relative chemical roles, with one reproducible role switch; autonomous memory and biological identity remain untested.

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

Chemical contrast is the across-cell standard deviation of $\log a_i$; its screening threshold is protocol-specific, not an identity definition. Tissue shape is measured from capped aggregate occupancy: the square root of the largest/smallest spatial covariance eigenvalue is one for a sphere and increases with anisotropy. The live studies described here stop at sixteen chemical compartments; a finer voxel grid resolves their shapes, not a many-cell chemical continuum.

The coupled update advances reactions/exchange, polarity, mechanics, volume-induced concentration conversion and division bookkeeping. It is **first-order operator splitting**; second-order frozen chemical substeps do not make the full moving solver second order. Qualified paths retain small phase increments and chemical rounding corrections. PyTorch keeps GPU arrays/matrices resident; custom CUDA computes mechanics, geometry, polarity and furrows. CPU references and independent frozen ODE solvers support numerical checks. [Backend scope](docs/backends.md). A [versioned opt-in optimization](docs/optimized_mature_backend.md) reduces measured mature-step time by 24.4% on the production GPU; its qualification is limited to the tested six-unit, 16-cell constant-adhesion cases.

Representative tested coefficients are $\epsilon=0.085$, $\gamma_0=1$, $K_V=12$, $R=3$, $A_0=4$, $\beta=2$, $D_a=0.02$, $D_b=0.55$, $c_\gamma=0.25$, $c_A=0.35$ and $\chi=0.35$. They are dimensionless, exploratory values; controls, timesteps, grids and observation windows belong to individual frozen protocols, not universal accuracy settings.

**Resource availability is assumed permissive.** Oxygen, nutrient supply, ATP and biomass synthesis are not simulated. Cleavage partitions existing target volume rather than producing tissue growth. Cell-cycle timing, reactions and active mechanics do not respond to resource limitation.

## Current claims

The mature-tissue intervention evidence uses **three histories (7, 8, 9)**, reused across assays. The inherited-development formation evidence uses a separate cohort of **three histories (1101, 1102, 1103)**. Each cohort is assessed separately. Cells, branches, preparations, pulses and numerical repeats are nested observations, not additional developmental replicas or population success probabilities. Claims below refer to qualified experiments with their stated initial conditions, coefficients and horizons.

| Finding | Supported claim and scope | Evidence |
| --- | --- | --- |
| Initiation differs from maintenance | Near-uniform chemistry can fail to organize under moving mechanics even when developed chemistry survives. Polarity-specific initiation suppression is demonstrated in **one of three histories**; the other two fail even without directional polarity tension. | [Initiation](docs/phase_carry_polarity_assessment.md), [maintenance](docs/phase_carry_maintenance_assessment.md) |
| Changing communication contributes to failed initiation | Preserving initial chemical conductances restores sustained patterns in all three tested mature histories, including the polarity-associated loss. This supports a conductance-mediated contribution, not network homogenization or complete causal mediation. | [Conductance controls](docs/polarity_conductance_controls_assessment.md) |
| Developed states can persist | Developed chemical contrast survives 240 elapsed units at both tested polarity-tension settings in all three histories. Actual frozen endpoint graphs support local uniform/patterned coexistence. Neither observation proves whole-system stability or cell autonomy. | [Maintenance and endpoint coexistence](docs/phase_carry_maintenance_assessment.md) |
| Chemical exchange transfers response tendencies | Selected exchanged cells respond closer to the chemical donor reference than to their original destination reference in all three histories, while concentrations reorganize. This is response similarity, not exact state transfer or donor equivalence. | [Moving exchange/response](docs/phase_carry_exchange_response_assessment.md) |
| Responses depend on collective context | Surrounding chemical allocation changes selected responses even with recipient chemistry, initial species amounts and physical fields matched. Moving tests retain immediate effects and selective delayed effects; these are finite-window, context-dependent phenotypes. | [Immediate amount-matched response](docs/moving_pulse_time_amount_response_assessment.md), [delayed moving response](docs/moving_recipient_amount_response_assessment.md) |
| Short repeated cleavage is numerically reproducible in tested preparations | One analytic preparation passes scoped spatial/time screens; three fresh histories each have four matched branches passing registered timestep and live-cleavage restart checks at grid 120³ through t=18. History 1103 uses a finer comparison ladder. Chemistry remains near uniform; these are numerical preparations for longer developmental tests. | [Earlier spatial/time qualification](docs/development_control_qualification_assessment.md), [fresh-history matched controls](docs/fresh_zygote_control_completion_assessment.md) |
| Larger mature timesteps agree in the tested short window | All twelve actual developmental endpoint contexts across histories 1101–1103 pass dt=0.00375/0.001875 comparisons at grid 120³ from t=18 to24, with inherited chemistry and mechanics. Independently reconstructed density-field and dense-spectrum differences remain below 0.001%. This qualifies a short mature clock screen, not long-window formation or persistence. | [Mature-timestep assessment](docs/fresh_zygote_mature_clock_fix_assessment.md) |
| Inherited developmental chemistry forms sustained differences | All three histories 1101–1103 form sustained chemical contrast in all four mechanical contexts, including feedback off, from actual t=18 developmental states through t=78. Both clocks agree at thresholds 0.05/0.1/0.2 and complete 24-unit persistence windows. Polarity tension delays onset modestly but is not necessary for formation here; its effect on final contrast varies between histories. Conductances fall 41–51%, while endpoint networks retain 4–6 growing chemical modes. This qualifies a 60-unit chemical formation window, not biological identities or 240-unit maintenance. | [Formation assessment](docs/fresh_zygote_formation_assessment.md) |
| Fresh developmental patterns persist as onset modes disappear | All three histories 1101–1103 retain contrast in all four contexts over t=78–258, completing 240 elapsed post-cleavage units since t=18. Both timesteps agree at thresholds 0.05/0.1/0.2, without sampled losses. Polarity/full-feedback branches lose all growing frozen-uniform modes in 3/3 histories while contrasts persist; feedback-off and tension/adhesion branches retain 1–2 modes. This supports finite-window chemical maintenance, not fixed cell identities or fresh-endpoint bistability. | [Long-maintenance assessment](docs/fresh_zygote_maintenance_assessment.md) |
| Fresh endpoint networks support distinct chemical outcomes | On polarity-tension and full-feedback endpoint networks, near-uniform starts return to uniform while inherited patterns and their sampled perturbations settle to stable patterns in 3/3 histories. Feedback-off endpoints support initiation and maintenance in 3/3 histories. Tension/adhesion near-uniform trials remain unresolved in histories 1101/1102; history 1103 forms a pattern. Both source timesteps agree. This is local frozen-network coexistence, not individual-cell identity or whole-system stability. | [Endpoint coexistence assessment](docs/fresh_zygote_endpoint_coexistence_assessment.md) |
| Cell-associated chemical roles mostly persist | Over t=78–258, both polarity-associated contexts and feedback-off retain sampled relative roles in all three histories. Cell 26 switches from relatively high to low activity in history 1101 tension/adhesion, despite persistent population contrast. Both clocks and three deadbands agree. Concentrations drift; persistence within a network does not establish autonomous memory. | [Cellwise persistence](docs/fresh_cell_persistence_assessment.md) |
| Exchanged chemistry can access another patterned state | In one selected contrasting pair per context, both exchanged cells remain donor-nearer in all three fresh histories and all four frozen endpoint contexts. Exact and amount-conserving swaps agree across both source clocks; small perturbations recover the original pattern. Donor-nearer can still be far from donor chemistry and does not establish autonomous identity or donor-like response behavior. | [Fresh-history exchange](docs/fresh_cell_exchange_assessment.md) |
| Post-exchange responses are donor-nearer | Selected exchanged cells respond more closely to donor than recipient controls in all three fresh histories and four frozen contexts, for ±10% pulses, both swap methods, both source clocks and both registered windows. Some responses still differ substantially from donors. This supports relative response similarity, not autonomous memory or transferred identity. | [Post-exchange response](docs/fresh_cell_response_assessment.md) |
| Dynamic neighbor responses modulate, but do not erase, donor-nearer behavior | Holding neighbors at their baseline concentrations retains donor-nearer responses in all selected fresh-history exchanges. Primary-window clamped/intact waveform changes span approximately 0.033%–13.566% of intact waveform RMS. Baseline chemical input remains; this does not establish independence from neighbors. | [Clamped-neighbor response](docs/fresh_clamped_neighbors_assessment.md) |
| Retained states respond differently in matched current surroundings | For selected targets in three existing histories (1101–1103), retained low/high states give distinct early equal-dose responses in both tested common current environments. Unpulsed states remain separated for 24 units; pulse-response differences are mainly transient. Smaller exploratory context effects are resolved in histories 1101/1102. This supports persistent state-dependent chemical behavior with tissue-context modulation, not autonomous identity. | [Three-history synthesis and history 1102 review](docs/history1102_current_context_assessment.md), [histories 1101/1103: low surroundings](docs/current_context_response_assessment.md), [high surroundings](docs/reciprocal_current_context_response_assessment.md) |
| Native developmental states have distinct response behavior | Actual t=258 developmental states, selected by earlier t=78 low/high activity, yield distinct equal-dose responses in both matched recipient positions in histories 1101–1103. All 24 registered contrasts agree across clocks. Unpulsed states remain separated over 24 units, while concentrations and responses adapt to recipient context. This links native developmental chemistry to behavior; selected extremes in one mechanical branch do not establish onset time, autonomous identity or a polarity-specific cause. | [Native developmental response assessment](docs/native_development_response_assessment.md) |
| Short-window state-response distinctions are stronger at later sampled developmental ages | With identical selected cell IDs and per-history doses, t18 states resolve only the high-recipient contrast in history 1102 over the first six units; t78 and t258 states resolve both recipient positions and pulse signs in all three histories. All t18 contrasts resolve over 24 units, showing that differences can grow during the assay. Crossed-age tests retain late-state response distinctions in early environments; early states in late environments remain below threshold. This survives moving mechanics in the selected high recipient in all three histories, for both pulse signs over six units. Environment age still changes the response waveforms. These immediate responses do not establish exact onset, durable memory or identity commitment. | [Developmental timing](docs/development_response_timing_assessment.md), [frozen crossed-age screen](docs/crossed_age_response_assessment.md), [moving crossed-age confirmation](docs/moving_crossed_age_response_assessment.md) |
| Late-state response distinctions survive a moving wait in early tissue | After a 24-unit wait with chemistry and mechanics co-evolving, late donor states in early recipient environments retain distinct six-unit pulse responses in all three existing histories, for both signs and clocks (normalized RMS 0.405–0.418; threshold 0.01). This retains about three quarters of the immediate response difference despite contact-network remodeling. Early states in late environments remain unresolved. Matched frozen-wait responses also remain distinct (0.357–0.367). Neighbors acquire different states during waiting, so this supports coupled-tissue history dependence; target-only memory in these crossed-age endpoints still requires matched current surroundings. | [Moving delayed confirmation](docs/moving_delayed_crossed_age_response_assessment.md), [frozen delayed challenge](docs/delayed_crossed_age_response_assessment.md) |
| The same fixed context can support two chemical states | Crossing two starting states with each selected fixed context yields two different stable equilibria in every tested fresh-history context. The exact local cubic and independent root checks confirm two stable positive equilibria and an intermediate unstable one. This supports conditional chemical memory under maintained neighbor supply, not autonomous identity. | [Crossed state/context assay](docs/fresh_crossed_context_assessment.md) |
| Equilibrium existence differs from retention after withdrawal | All tested fixed contexts retain two stable equilibria down to sampled coupling 1e-8, with no positive fold detected; the low branch approaches the excluded zero-concentration boundary. In preselected polarity contexts, abrupt reduction to 1% switches the old low state to high in histories 1101/1102 while the low equilibrium remains stable; history 1103 retains it. This is conditional state retention, not autonomous memory. | [Coupling continuation](docs/fresh_coupling_continuation_assessment.md) |
| Withdrawal rate affects state retention | In preselected polarity contexts from histories 1101/1102, immediate and 1-unit withdrawal to 1% coupling lose the low state, while 10–1,000-unit ramps preserve the low branch. Waiting 1,000 units before an abrupt drop does not rescue it. History 1103 retains low under all tested schedules; high controls stay high. This is rate-dependent retention under fixed neighbor support, not autonomous memory. | [Withdrawal-rate assay](docs/fresh_withdrawal_rate_assessment.md) |
| Withdrawal depth and rate jointly affect retention | The sampled duration/strength map passes in three preselected history contexts. In 1101/1102 the shortest tested low-retaining ramp rises from 10 units at 1% final coupling to 30 at 0.3% and 100 at 0.1%; these are grid values, not exact thresholds. High-state controls remain high. The environment remains externally clamped. | [Withdrawal map](docs/fresh_withdrawal_map_assessment.md) |
| Evolving finite neighbors can sustain distinct chemical states | With all 16 cells evolving and conservative target-contact modulation, two target preparations produce distinct stable outcomes in 6/9 tested schedules in each of histories 1101/1102 and 9/9 in 1103. Qualitative withdrawal outcomes match clamped controls despite changed concentrations. This supports collective chemical persistence on frozen geometry, not autonomous identity or finite metabolic-resource independence. | [Finite evolving neighbors](docs/fresh_finite_neighbors_assessment.md) |

These findings explain conditional organization within the supplied regulatory and mechanical rules. They do **not** establish autonomous or inherited biological cell types, a prescribed number of identities, a chemically selected tissue axis, or differentiation in a living embryo. [Evidence ledger and original-method precision audit](docs/results_ledger.md).

## Open failures and missing evidence

1. **General geometric transport closure fails its accuracy screens.** The overlap-to-area/center-distance approximation passes flat orthogonal references but fails tested curved, separated and nonorthogonal contacts. Conservative bookkeeping and voxel refinement do not remove this modeling error. General tissue-continuum interpretation remains unsupported. [Closure tests](docs/geometric_transport.md).
2. **General developmental convergence remains unestablished.** Historical coarse-grid and timestep failures are retained. All twelve matched preparations across fresh histories 1101–1103 pass their registered short-window timestep screens: 0.00046875/0.000234375 for histories 1101/1102, and 0.000234375/0.0001171875 for history 1103. The latter's original coarse spectral failure remains failed; its finer control study is separately accepted. The actual endpoints also pass dt=0.00375/0.001875 through the separately audited 60-unit formation window, physical t=18–78, at grid 120³. The largest reconstructed native-field and dense-spectrum discrepancies are 0.01891% and 0.10018%, within unchanged 1% gates. Five sampled contact-support mismatches remain visible. These comparisons do not establish an asymptotic convergence order or qualify other histories, spatial resolutions or horizons. The separately audited t=78–258 continuation also passes all twelve timestep comparisons, with maximum native-field/spectral discrepancies of 0.00084%/0.09969% and two retained contact-support mismatches. Together these windows cover 240 elapsed post-cleavage units, while general spatial/temporal convergence and individual-cell identity remain unestablished. [Maintenance acceptance](docs/fresh_zygote_maintenance_assessment.md). A finer shape grid does not add chemical compartments. [Retained fresh-zygote failure](docs/fresh_zygote_pilot_assessment.md), [scoped matched-control acceptance](docs/fresh_zygote_control_completion_assessment.md), [formation acceptance](docs/fresh_zygote_formation_assessment.md), [retained refinement failures](docs/repeated_development_gpu_assessment.md), [earlier spatial/time qualification](docs/development_control_qualification_assessment.md).
3. **Older no-carry measurements are not retroactively accepted.** Original-method timing, response amplitudes and spectral trajectories require their own correction-aware rederivation. Later passes apply only to their tested windows and preparations. [Claim/dependency audit](docs/results_ledger.md#phase-update-precision-audit).
4. **The initiation mechanism is not fully isolated.** Conductance interventions identify a contribution; necessity across fresh histories and parameters, chemical modulation of polarity versus geometric cues, and complete coupled stability remain unestablished. [Mechanistic limits](docs/polarity_conductance_controls_assessment.md).
5. **Identity requires further behavioral and developmental evidence.** Native developmental states now show distinct responses in selected cells from three histories, with a coarse temporal comparison now supporting stronger short-window distinctions at t78/t258 than t18. Exact onset and prevalence remain unmeasured. Persistence and context sensitivity do not establish autonomous memory, commitment, inheritance through later divisions or distinct biological function. Larger independent cohorts and biological calibration remain necessary.
6. **Activator–inhibitor-specific shape organization is unproven.** Cleavage and packing produce anisotropy, including in controls. An additional persistent chemically caused axis, folding or large structural organization has not been demonstrated. [Shape controls](docs/shape_persistence.md).
7. **Cavitation and metabolism are absent.** Geometric gaps do not model a blastocoel. Cavitation would require solute/water transport, barrier permeability and pressure coupled to mechanics; resource limitation would require additional metabolic balances.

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
