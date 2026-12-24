# Current scientific decisions

The [README](../README.md) explains the model and five core claims. Detailed
results and dated execution history belong in the [results ledger](results_ledger.md)
and [lab notebook](lab_notebook.md).

## What the evidence supports

- **External-source withdrawal changes, rather than simply erases, chemical
  contrast.** In a [bounded follow-up](identity_window_withdrawal_assessment.md),
  the original G-high group remains while coexpressing cells become
  N-dominant after abrupt or ramped source removal. Two source-free coupled
  endpoints pass local finite-difference stability checks, and 72 paths pass
  registered screens and a saved-data recount. This is one fixed graph with
  four constructed profiles and a dynamically coupled endogenous ligand pool;
  neither cell autonomy nor embryonic fate is established.

- **A source-dependent identity split is promising but provisional.** In the
  [window-hold study](identity_window_hold_assessment.md), four patterned seeds
  split into G-high and coexpressing chemical profiles at one shared-pool
  source; the preregistered mixed G/N criterion remains negative. Uniform and
  common controls disagree in contrast across solvers. This does not establish
  autonomous identity or independence from the held ligand source. An
  [independent saved-data recount](../archive/study-reviews/2026-11-20-identity-window-hold/assessment.md)
  supports the registered outcomes and selected held-source stability checks,
  while identifying incomplete original dependency/output provenance.
  A separate [withdrawal study](identity_window_withdrawal_assessment.md) has
  now tested the patterned shared-pool endpoints.

- **Remeshed loading reached smaller contacts but contains a known runner
  defect.** The [completed centroid panel](centroid_remesh_release_assessment.md)
  reports an F24 bracketed release, but near-release refinement can discard
  remapping; F4 stopped before its horizon. Treat the reported outcomes as
  provisional: an [independent saved-data audit](centroid_remesh_release_v1_independent_audit.md)
  confirms the defect affects F24 as well as F4. A corrected comparison is
  separately registered. The contact law and drag are uncalibrated.

- **Sampled reactions are reproducible but cannot certify event absence.**
  The reaction screen marks all 1,792 saved mesh intervals unresolved despite
  positive recorded samples; its independently reconstructed KKT values agree
  within 5.16e-13. Frozen-geometry artificial controls show a hidden crossing
  and grazing can evade three samples. This is not a moving event, valid
  continuous-trajectory enclosure or physical contact-opening result. The
  expanded independent audit lacked the producer's intended 6 GiB cap, with no
  observed memory problem. [Assessment](mesh_reaction_sampling_assessment.md).

- **Fixed-iteration retraction passes a separate bonded moving test.** Two
  fixed Newton updates pass independent reconstruction of 3,584 saved trials;
  a separately registered 12-path moving panel passes 266 independent checks.
  Maximum work–energy residual is 1.14449e-7 against 1e-6 and the old/new
  endpoints differ at most 6.30e-14 model lengths. This is a new method and
  does not retroactively pass the earlier strict metadata audit or qualify
  opening. [Assessment](fixed_iteration_midpoint_assessment.md).

- **Saved mesh paths lack event-certifying interval bounds.** An independently
  checked availability screen marks all 1,792 saved intervals unresolved;
  positive saved reactions do not certify behavior between frames. No
  continuous mesh-trajectory enclosure provider exists and the analytic
  event helper is not integrated into the solver.
  [Assessment](mesh_event_availability_assessment.md).

- **Midpoint improves the fixed-bond work budget; strict audit has a metadata
  discrepancy.** All 12 same-load midpoint paths meet the registered numerical
  gates, and the independent reconstruction passes 251/254 checks. Its strict
  overall result remains failed because independently summed volumes cross the
  Newton stopping threshold on three paths, changing recorded iteration counts;
  reconstructed positions still agree within 8.2e-14, and a separate replay
  reproduces the producer's stopping decisions. A 32-sector endpoint
  refinement ratio is about 4; the 16-sector ratio is below its resolution
  floor. This fixed-bond screen does not qualify an event.
  [Assessment](deformable_gap_midpoint_assessment.md).

- **Event edge-case controls are conditional on supplied interval bounds.**
  A standalone helper and analytic controls address boundary roots, grazing,
  multiple roots and negative-gap predictors. It is not connected to the mesh
  integrator, which does not yet supply certified continuous-trajectory
  enclosures; no physical event is qualified.
  [Controls](contact_event_certification_controls.md).

- **The deforming shared-shape gap pilot did not open.** A new, uncalibrated
  two-shell mobility and scalar-gap model passed static gradient, pullback and
  constraint audits, but all four loaded moving paths remained bonded and failed
  the 1e-6 energy budget. The finer residuals are 2.29e-4 and 2.47e-4 for 16
  and 32 sectors; the independent audit reconstructed all eight paths. An
  initial-state reaction analysis suggests the prescribed peak force was below
  the assumed model's opening threshold, but is exploratory. Open-phase
  transport and topology maps were not exercised. Exact-boundary and multiple
  reaction-root cases need event-locator work before a stronger-load run.
  [Assessment](deformable_shared_gap_assessment.md).

- **Loaded bonded doublets deform, with marginal mesh agreement.** A
  separately registered finer-clock follow-up passes its numerical gates and
  1,139 independent checks after the original panel failed the energy budget
  at both coarse loaded paths. The matched load changes interface area and rim
  position, but the 16/32 response differs by 49.35–49.44%, just below the 50%
  finite screen, and the nodal force changes with mesh sampling. Passive
  transport is one-way and the collision checker is shared with the producer.
  Bonded topology, short horizon and uncalibrated loading do not qualify
  deformable contact opening or remeshing.
  [Assessment](deformable_loaded_contact_assessment.md).

- **A reduced cohesive doublet opens and recloses under load.** A one-coordinate
  rigid-shell model with a continuous assumed cohesive energy and an externally
  prescribed force opens at t=0.5 and closes at about t=3.25444. A separately
  registered finer-clock follow-up passes all 30 cases and independent
  reconstruction; the original coarse-clock panel failed its energy and
  reference gates and remains recorded. A finite, well-mixed pool exchanges
  passive tracer during separation. The finite contact switches as a whole:
  this does not resolve progressive peel, rim motion, fluid film creation or
  force-driven detachment in the deformable free-surface solver. The material
  and transport laws are uncalibrated.
  [Assessment](cohesive_rigid_contact_assessment.md).

- **Prescribed opening and rejoining conserves the finite-pool tracer.** The
  event map duplicates and separates the two closed shells, creates a lumped
  film from a finite donor pool and returns it on rejoining. In 36 engineered
  cases, an independent audit confirms shell geometry, event energy-jump
  bookkeeping, amount mapping and zero direct transfer across the positive
  gap. Events and rigid motion are imposed, the film is lumped, and the
  clock comparison is a constant-epoch semigroup check. This does not qualify
  force-driven detachment, tangency, wetting-film mechanics or topology
  discovery. The first run's serialization failure is preserved.
  [Assessment](consistent_metric_contact_event_assessment.md).

- **Passive exchange on moving doublets passes a one-way replay check.** On
  12 audited consistent-metric fixed-bond paths, mesh-derived contact areas and
  volumes drive conservative two-cell tracer exchange; a fixed-area control,
  two transport substep choices and independent quadrature pass the registered
  checks. Finer-clock distorted-case concentration shifts of 2.78e-8–4.59e-8
  exceed the declared 1e-9 numerical floor, while the 32/64 control shifts do
  not. Permeability is uncalibrated and these are small model-unit effects.
  No medium, topology change, reaction or feedback is modeled.
  [Assessment](consistent_metric_transport_bridge_assessment.md).

- **Consistent friction passes the matched-clock finite-mesh screen.** The
  unchanged candidate with common distinct 1/8192 and 1/16384 timesteps passes
  the registered time and 16/32/64 adjacent-mesh response checks, with finer
  clock differences 30.03% and 18.98% of the smaller response versus the 50%
  limit. Independent audit reconstructs all 12 trajectories and 1,152 steps.
  This post-result-informed, fixed-contact manufactured-doublet test does not
  establish asymptotic convergence, changing-contact mechanics, biological
  calibration or readiness for developmental chemistry coupling. Earlier
  failed clock and spatial screens remain recorded.
  [Assessment](rim_consistent_metric_matched_clock_assessment.md).

- **The earlier consistent-metric panel failed its clock gates.** A consistent
  piecewise-linear surface-plus-rim metric satisfies the
  exact-subdivision pullback checks without changing friction length or energy.
  All 12 moving paths reach the endpoint and pass independently reconstructed
  sampled-frame physics checks, but four backtrack and fail their prescribed
  clocks. Raw 16-to-32 and 32-to-64 shape-response differences are about 30%
  and 19% of the smaller effects, respectively, below the nominal 50% bound;
  the comparisons are unqualified, and 32/64 use different requested caps.
  The subsequent common-clock test above passes its finite-level screen.
  Friction remains uncalibrated and the original spatial failure stands.
  [Assessment](rim_consistent_metric_assessment.md).

- **Both the projected friction metric and additional motions affect the
  matched doublet response.** A restricted refined-mesh trajectory keeps every
  vertex in the coarse prolongation subspace while using the full projected
  fine metric. At the finer clock, the coarse-to-restricted increment is
  -2.0402e-5 and restricted-to-unrestricted is -1.3517e-5; both are stable
  across clocks and exceed the prespecified diagnostic floor. Independent
  reconstruction passes all four paths. These ordered finite-time differences
  are path dependent, not unique causal fractions or a solver qualification;
  the independent-mesh spatial gate still fails. The friction remains
  uncalibrated. [Assessment](rim_line_friction_restricted_motion_assessment.md).

- **Matched clocks do not clear the 16-to-32 mesh discrepancy.** On the same
  two finer clocks, time checks pass on all three representations, but the
  independent 16-to-32 response differs by about 55.9% of the smaller response,
  above the 50% spatial limit. The exact-facet nested response shifts strongly
  from the original 16-sector response, with the remaining nested-to-32 change
  below the registered 25% diagnostic floor. This stable, path-dependent
  breakdown does not uniquely separate added motions from the changed discrete
  metric, establish spatial convergence or qualify chemistry coupling.
  [Assessment](rim_line_friction_matched_clock_assessment.md).

- **Same-surface refinement exposes strong instantaneous mesh motions.** Exact
  subdivision preserves the 16-sector surface and volumes, while the additional
  velocity directions increase instantaneous dissipation for both starts. The
  separately registered 1/2048 versus 1/4096 follow-up passes its same-mesh
  response and energy time screens and an independent frame audit; earlier
  failed time checks remain recorded. This does not resolve the earlier spatial
  discrepancy or qualify the different geometries. The subsequent matched-clock
  comparison above addresses the mixed clocks, but the spatial gate still fails.
  Friction remains uncalibrated and mechanics is not qualified for coupling.
  [Assessment](rim_line_friction_nested_finer_time_assessment.md).

- **Finite contact-line friction reduces but does not clear mesh sensitivity.**
  The tested uncalibrated law preserves surface-energy forces and adds a
  length-weighted rim drag. Its static and moving numerical checks pass
  independent reconstruction, while the registered 16→32 shape-response
  difference remains about 56% of the smaller effect, above the 50% limit.
  The 32→64 pair passes, but the overall screen fails and no biological
  calibration or coupling follows. [Assessment](rim_line_friction_moving_assessment.md).

- **The 64-sector response has a qualified temporal check.** Eight paths
  actually accepted distinct 1/4096 and 1/8192 steps; the resolved shape,
  combined and interaction contrasts pass the registered time comparisons,
  and an independent audit reconstructs all 384 steps. Uniform-volume
  response remains below the detection floor. This single-mesh temporal
  result does not fix the failed spatial comparison or qualify coupling.
  [Assessment](rim_n64_clock_assessment.md).

- **Removing discrete patch-boundary loads at a frozen state reduces the
  initial shape/control area-rate contrast, but is not a mechanics fix.**
  The exploratory counterfactual changes both control and shape velocities
  substantially after global volume reprojection; it does not specify an
  energy or moving boundary law. Raw force and rate reconstruction succeeds;
  the independent audit's initial absolute ratio check failed for small
  volume contrasts, while a separate scale-aware check passed.
  [Assessment](rim_line_load_counterfactual_assessment.md).

- **The prescribed shape change also unbalances the idealized contact rim.**
  A post-result analytical and independently audited comparison predicts a
  continuum rim-force residual of 0.0375236 for the shape and combined maps,
  versus zero for control and uniform volume; discrete shape-minus-control
  estimates approach that value under refinement. This is a mechanistic clue
  about the manufactured starting condition, not a causal proof or a
  biological measurement. [Assessment](rim_affine_young_exploratory_assessment.md).

- **The saved-frame force split explains part of the reported rate without
  proving a cause.** Independent reconstruction finds large, opposing changes
  in free-surface and interface energy gradients for the shape/control
  comparison; the direct inverse-friction change is small in this particular
  decomposition. The contact-area gradient is almost entirely at the rim
  because the interface remains planar, so rim localization of that
  observable is not evidence that rim forces alone cause the mesh failure.
  [Assessment](rim_localization_assessment.md).

- **Fixing volume does not remove the moving-cap mesh sensitivity.** In the
  audited three-mesh, 24-path factorial, the volume-preserving shape response
  grows in magnitude as resolution increases and fails both signal-relative
  mesh gates; the uniform-volume effect is below the declared response floor.
  The 64-sector control and volume paths partly share accepted timesteps, and
  nodal forces had to be reconstructed because their arrays were not saved as
  registered. This is one manufactured fixed-bond preparation, not qualified
  developmental mechanics. [Assessment](rim_cap_shape_volume_assessment.md).

- **A short moving-rim response remains mesh-sensitive.** A manufactured
  Young-balanced cap and a 5% axial shape-and-volume perturbation each pass
  individual mechanics gates at two meshes and two timesteps, but their
  paired contact-area response differs by approximately 105% of the smaller
  effect across meshes, exceeding the registered 50% limit at both clocks.
  An independent audit confirms the failure; absolute comparisons alone
  would not resolve this response. This is one fixed-bond fixture and does not
  establish a convergence rate or qualify chemistry integration.
  [Assessment](rim_moving_balanced_cap_assessment.md).

- **Smooth-shell and balanced-rim controls are useful but limited.** A short
  volume-constrained ellipsoid motion passes its registered three-resolution,
  two-clock comparison and independent frame audit; its allowed energy error
  exceeds the observed loss and its meshes represent different approximations.
  Separately, analytically balanced caps show decreasing discrete rim-force
  mismatch on refinement, whereas changing tension alone leaves the old
  faceted doublet unbalanced and mesh-sensitive. These screens do not qualify
  moving contacts, mechanics–chemistry coupling, or embryo predictions.
  [Smooth-shell assessment](smooth_shell_dynamic_refinement_assessment.md),
  [rim-force assessment](rim_young_force_assessment.md).

- **The initial mesh sensitivity has an algebraic explanation, with limits.**
  Exact subdivision preserves energy and volume virtual work, but changes
  the area-lumped metric and allows additional velocities. The saved doublet's
  dissipation changes from 0.260498 (coarse) to 0.351474 (coarse subspace,
  fine metric) to 2.461787 (full fine space). Controlled faceted and smooth
  sequences behave differently; the comparison does not qualify the solver.
  The original float64 directional-derivative gate failed, while a separate
  wider-precision follow-up supports cancellation. The failure remains part
  of the record. [Diagnostic](rim_force_metric_assessment.md),
  [derivation](rim_nested_refinement_derivation.md).

- **Time refinement passes on one fixed mechanics mesh, but the nested-mesh
  screen fails.** Three distinct step sizes from the identical remeshed
  doublet satisfy the registered trajectory comparisons to time 0.25 and
  pass an independent 448-frame audit. A separate two-mesh comparison fails
  its energy-agreement threshold even though individual trajectory guards
  pass. A separately registered follow-up passes within-mesh checks at two
  finer timestep caps, while the unchanged between-mesh energy gate fails at
  both. Initial discrete dissipation differs by 9.45-fold before evolution.
  The cause is unresolved and spatial mechanics remains unqualified for coupling.
  [Time assessment](rim_same_start_refinement_assessment.md),
  [mesh assessment](rim_uniform_refinement_assessment.md),
  [clock follow-up](rim_uniform_refinement_clock_assessment.md).

- **Small perturbations decay in the sampled fixed population.** A 16-cell
  shared-pool/ring model with dynamic ligand was locally stable at the tested
  coexpressing start; tiny prescribed differences did not generate sustained
  anticorrelated G/N contrast with or without the applied uniform source
  ramp. A single equilibrium branch was sampled, not all possible states.
  The first run failed a ligand-budget gate; a separate tighter numerical
  repeat passed the original gates and independent audit. This does not rule
  out noise-driven or division-associated formation under other conditions.
  [Assessment](identity_mode_ramp_assessment.md).

- **Noise-formed profiles show a reproducible shared-pool perturbation response.**
  In 32 new chemical preparations at uncalibrated Ω=300, N-dominant removal
  yields 2.621 ± 0.152 more newly N-dominant survivors per preparation than
  untouched (29 eligible on both timesteps); adding four N-dominant copies
  yields 4.250 ± 0.601 more newly G-dominant hosts than adding four coactive
  copies (32 eligible). These paired means ± standard errors have the same
  direction at both clocks; one removal eligibility differs across clocks
  within the registered limit. The model projects negative states without
  counting projections, so clipping-rate sensitivity was not assessed. These
  are stochastic chemical seeds, not embryo histories, measured lineages,
  physical divisions or calibrated autonomous identity.
  [Assessment](identity_noise_independent_robustness_assessment.md).
- **Conditional chemical organization.** The qualified fresh Gierer–Meinhardt
  histories support persistent chemical differentiation, different opportunities
  for initiation and maintenance, and sensitivity to the surrounding network.
  These results do not establish autonomous identity. Regulatory histories
  1201/1202 retain their source-clock failures; an algebraic check or a frozen
  assay does not promote those developmental trajectories.
- **A resolved contact-transport response.** In the qualified confined four-cell
  preparation, changing versus fixed chemical conductances produces maximum
  normalized responses of **0.02195/0.01885** for formation/maintenance. Added
  tension/adhesion/polarity chemical responses remain below **0.01**, although
  mechanical areas change. Opposing transplanted profiles persist; the formation
  preparation does not produce opposing marker-profile groups. This is one
  engineered preparation, not a developmental cohort.
  [Qualified coupling](mechanics_integration.md#accepted-follow-up-result).
- **A structural constraint on the current two-gene circuit.** Distinct stationary
  profiles with common coefficients lie on one decreasing N/G curve even with
  different local signals. This constrains latent activities; it does not alone
  rule out coexpression or biological identity. Pooled fluorescence correlation
  also depends on class composition and observation variation.
  [Derivation and limits](regulatory_constraint_assessment.md).
- **Conditional cell-intrinsic regulatory memory.** All 24 selected formed
  G/N preparation pairs reach distinct stable states under identical supplied
  receptor input, regenerate their activities, recover after a progenitor mix
  and R/E reset, and respond differently to a common weak pulse before returning.
  Both inherited sources and solvers agree. Closed autocrine and blocked-input
  controls instead merge; memory therefore requires the supplied input in this
  assay. Autoactivation removal also produces continuous same-root merging,
  but changes drift/capacity and does not isolate feedback architecture or
  establish biological necessity. Same reused preparations, no new histories
  or autonomous biological lineage. [Memory result](intrinsic_memory_assessment.md),
  [comparator](published_circuit.md),
  [earlier maintenance control](self_activation_maintenance.md).
- **Conditional transmission through one division.** With full local ligand
  dynamics, every tracked daughter of the preselected G/N mothers retains,
  regenerates and remains close to its maternal profile in all 24 reused
  preparations through a prescribed 32→64 split. The paired adverse challenge
  contrast resolves in 21/24 locally; all return close to sham. N-like cue
  displacement remains below the individual floor, so its positive evidence
  is partition recovery and regeneration. This is selected-family heritable
  memory under support, not all-cell allocation, moving 3D development or
  autonomous biological identity. [Division result](division_memory_assessment.md).
- **Fresh formation followed by autonomous regulatory state choice.** In 13/24
  new, unselected chemical preparations, opposing profiles form from identical
  progenitors and pass retention, effective adverse challenge, return and
  regeneration through two prescribed 16→32→64 splits under the same three
  tested receptor-input values. All 50 stable G-origin and 143 stable N-origin
  families pass their applicable memory criteria; cells are nested observations.
  Naive progenitors follow the inputs, while formed profiles retain their choice.
  Permissive input is still required, 180/384 source cells remain coexpressing,
  and no fresh zygote history or 3D movement is tested.
  [Fresh-cohort result](fresh_identity_assessment.md).
- **Population-generated support can sustain regulatory choices.** With
  unchanged kinetics, all 24 raw fresh endpoints continue under endogenous
  shared/local ligand, a common benchmark and a matched rewired control. Shared ligand passes
  the full formation-to-two-division criterion in 13/24; all 143 stable N and
  50 stable G origins regenerate and inherit. No receptor signal is supplied
  in the natural branches. The local and rewired conjunctions pass in 0/24,
  exposing communication dependence rather than isolated-cell independence.
  Four of eight effectively challenged, local-stable divided G families recover
  late after transient band loss; they fail the stricter registered return flag
  because it also requires retention during exposure. Same 24 preparations,
  zero new histories or physical divisions.
  [Endogenous-support result](endogenous_identity_assessment.md).
- **Communication affects both formation and support.** The fixed matched
  comparison gives retained opposition in 13/24 shared, 2/24 local, 0/24
  autocrine and 0/24 fixed-input preparations; noise-off controls remain C.
  In undivided continuations, a floor on received local ligand or replay of
  the same failed donor's mean protects all 50 stable G origins, versus six
  natively. Both restore the source-eligible preparation criterion to 13/24.
  Mean replay also converts all 180 C sources to G, whereas the floor converts
  three; neither intervention is a closed autonomous receiver population.
  Local versus autocrine remains unresolved. The shared–fixed-input formation
  contrast includes temporal input-history differences. Same 24 preparations,
  no new histories, inheritance or exact stochastic cellwise convergence.
  [Communication result](communication_identity_assessment.md).
- **Newly instructed choices show conditional intracellular memory and later transmission.**
  At identical evolving donor input, selected G/N descendants remain distinct
  and regenerate in 24/24 reused preparations per context. In the fixed first
  six, both profiles retain and regenerate through a later 64→128 split;
  native local G is close to no-birth in 5/6, despite 6/6 band retention.
  Reciprocal N→G instruction persists in 24/24 shared and 21/24 local
  preparations; the other three are mixed, not N recoveries. Continuing input,
  prescribed graph division and selected descendants bound these claims.
  [Identity battery](identity_next_assessment.md),
  [open experimental and 3D gates](identity_next_external_gates.md).
- **Selected regulatory choices tolerate an unequal chemical partition.**
  Both established profiles retain their strict bands and regenerate in all
  six reused preparations per communication context after one conservative
  opposing G/N amount split. The same local G preparation misses quantitative
  proximity to no birth (0.011996 versus a 0.01 limit); retention is a separate
  outcome. All 288 paths and their independent audit pass. No new preparation,
  physical division, zygote history or signal-independent identity is added.
  [Integration battery assessment](identity_integration_battery_assessment.md).
- **Established regulatory choices persist while contacts move.** In one
  engineered, fixed-volume four-cell-plus-medium preparation, all four selected
  G/N profiles retain their late bands and regenerate across all 32 numerical
  paths. With full feedback, fixing versus evolving chemical contacts changes
  normalized G/N by 0.01529, above the 0.01 model-response floor; added
  tension/adhesion and polarity contrasts are below it. Feedback-off also
  retains the profiles. This is maintenance under endogenous ligand, not new
  fate formation, division, a zygote history or free-tissue qualification.
  [Integration battery assessment](identity_integration_battery_assessment.md).
- **Numerical progress with an open mechanics gate.** The free bonded doublet
  and confined contact model pass their registered numerical tests. Free curved
  four-cell recovery reaches time 180, but raw rim force, finer-mesh settling
  and one fitted-angle spatial trend still fail. Exact clock/collision
  components pass separately; they do not qualify the full recovery or prove
  continuous collision safety. [Mechanics](mechanics_integration.md),
  [component qualification](vertex_numerics_qualification.md).
- **An unseen fixed-topology four-cell preparation passes revised mechanics
  criteria.** All six mesh/timestep paths pass the registered quadratic-rim,
  shape-speed proxy, volume, energy and retained comparison gates. A separate
  sampled surface comparison meets the earlier 0.005 L transient and 0.002 L
  endpoint comparators. The original raw-rim gate fails on all paths, and the
  original full-speed gate fails on the finer meshes. A later independent
  mechanics audit reconstructs sampled forces and all 32 mesh maps. Its
  floating-point collision reader flags 18 pairs; independent exact arithmetic
  finds shared-vertex-only contact for those stored coordinates. This is not
  a clearance or continuous-time guarantee. Contact creation/loss in free curved tissues and physical
  division remain open; the restricted confined bridge has separate passing
  contact-event controls.
  [Result and limits](free_four_cell_unseen_assessment.md).
- **Prescribed curved contact and transport benchmark.** Four cells in two
  disconnected doublets undergo an imposed contact–gap–contact sequence.
  All 36 passive-transport cases, 18 controls and 33 saved meshes pass the
  declared tests and independent reviews. The positive gap is measured from
  vertices; a finite well-mixed pool is not a resolved extracellular space.
  The same mesh fails the existing quality guard before its contact vanishes,
  leaving force-driven topology change open.
  [Assessment](curved_contact_manufactured_assessment.md).
- **High-tension bonded-interface pilot.** Two carried-clock trajectories
  reduced contact area by about 98.2% and then stopped near time 61.36 at the
  0.05 triangle-quality guard, with positive contact area. The lowest-quality
  accepted faces touch the rim. A post-result single-edge-flip screen found
  no improving local proposal. These are exploratory, single-mesh paths with
  no collision check or topology change; they locate a numerical barrier,
  not a physical detachment. [Details](curved_contact_manufactured_assessment.md).
- **A short remeshed bonded continuation passes its numerical screen.** A
  coordinated strip replacement improves minimum quality to 0.2454 on both
  stopped endpoints while passing the declared static surface, volume,
  energy and sampled-intersection bounds. Both remeshed paths advance 0.125
  time units; their unremeshed controls cannot take a step. The positive
  remesh energy jump is reported separately from physical dissipation. The
  accepted states were independently reconstructed and checked; continuous
  collision safety, mesh and timestep convergence, and contact loss remain
  untested. [Assessment](rim_strip_retriangulation_assessment.md).

## Completed checks and next decision

1. **CPU export dependency repaired.** Four original 32/64-cell checkpoint
   exports match exactly in an isolated source export, without retired GPU
   adapters, a compiler or a loaded CUDA binary. The complete historical
   producer signatures and amount/correction checks remain mandatory. This is
   a tested source change, not qualification of a mechanics restart or a claim
   that the old repository HEAD is repaired.
   [Scope and evidence](regulatory_export_portability.md).
2. **Residual speed has little effect on shared contact areas in the saved
   late window.** Tangential motion accounts for 99.50–99.98% of squared speed;
   physical contact changes are 0.0037–0.0054% over time 170–180. Medium/fine
   areas still differ by 1.606%, and force/settling failures remain. Park more
   full free-four-cell reruns; use the qualified confined preparation for
   chemistry while general mechanics remains unqualified. This diagnostic
   covers cell–cell conductances, not medium exchange or chemical outcomes.
   [Analysis and limits](contact_area_rate_assessment.md).
3. **Coexpression scorecard complete; model comparison blocked.** Use all four
   marker-class proportions, with embryos averaged within four experimental
   litters. Endpoint treatment effects on double-positive fraction have mixed
   signs across litters. Separate rank diagnostics from class composition;
   different starting/endpoint scales do not measure same-cell transitions.
   Before another fit, justify the model-to-marker map, separate starting
   initialization and observation uncertainty. Late and reserved data stay
   closed. The completed four-class audit finds identical attainable quadrants
   for the two inverse-ordered three-point examples; common high/low cuts also
   fail to reconstruct two endpoint embryos and the pooled endpoint labels.
   Stop empirical circuit comparisons pending justified observation inputs.
   [Measurement requirements](coexpression_observation.md),
   [four-class result](four_class_attainability_assessment.md).
4. **Theoretical formation gate completes without sustained differentiation.**
   One fixed 16-cell ring and a matched dynamic shared-pool preparation amplify
   small receptor differences transiently, then suppress them. No tested seed
   produces resolved opposing G/N contrast. One hundred CPU integrations pass
   376 numerical checks and 1,583 independent reconstruction checks. The local
   lowest nonuniform mode peaks at gain 6.38 but ends at 0.000320; the shared
   transverse block peaks at 4.62 and ends at 0.001204. This model-unit assay
   does not repair the empirical observation map or establish biological
   identity. Stop automatic progression to division from this preparation;
   investigate the source of a differentiation trigger as a separate question.
   [Formation result](regulatory_network_formation_assessment.md).
5. **A brief reception cue leaves transport-dependent regulatory contrast.**
   With fixed source kinetics, an imposed alternating ±3% reception bias over
   time 0–10 establishes opposing profiles in both preparations. After bias
   removal, shared dynamic ligand supports a retained, strengthening split
   through time 100; the local-exchange ring loses it. Maintained-bias controls
   remain split and no-cue controls remain uniform. All 64 segment integrations
   pass 348 numerical gates and 1,652 independent audit checks. This is one
   engineered theoretical setting, not spontaneous differentiation or autonomous
   identity. Because transport also changes the cue-established state, the next
   control must compare transport from a common physical state before attributing
   the difference specifically to maintenance. Growth/division remains parked.
   [Temporary-cue result](regulatory_ligand_pulse_assessment.md).
6. **Common-state transport control retains the split in both preparations.**
   Starting from identical cue-established G/N/R/E, uniform ligand and cumulative
   budgets at time 10, local and shared transport both retain opposing profiles
   through time 100. Local G/N ranges are 0.62712/0.37548 versus shared
   0.89038/0.94681; all four variants and reversed cues agree. Twenty-four
   continuations pass 348 numerical gates and 1,553 independent checks; shared
   source replays are bitwise exact. The prior local-pulse loss depends on the
   state formed during cue establishment, rather than a general inability of
   local transport to maintain the shared preparation's split. Intracellular
   priming versus inherited ligand context remains unresolved. This is
   finite-window profile retention, not autonomous identity or inheritance.
   [Common-state control](common_state_transport_assessment.md).
7. **Crossed transfer separates initial intracellular priming from ligand history.**
   With identical local transport after time 10, local-cue G/N/R/E profiles fade
   with either inherited ligand donor, while shared-cue profiles persist with
   either donor. All four variants and both orientations agree. Thirty-two
   continuations pass 432 numerical gates and 2,049 independent checks; both
   native/sham replay controls are bitwise exact. Retention follows the inherited
   intracellular block for these four starts, while ongoing endogenous ligand
   feedback remains active. This closes the bounded two-block comparison; it
   does not establish autonomous identity or locate memory in individual genes.
   A growing-graph pilot is the next design decision after conservative division
   and timing rules are specified, rather than another donor-component sweep.
   [Crossed state-transfer result](ligand_state_transfer_assessment.md).
8. **One conservative graph cleavage preserves the copied profile.**
   A bounded 16-to-32 pilot retains mother-aligned opposing G/N profiles. The
   exact-lift control matches undivided dynamics; a distance-scaled ring retains
   somewhat stronger contrast. Erasing intracellular differences while keeping
   inherited ligand produces no resolved reconstruction. Thirty-two runs pass
   500 numerical gates and 2,214 independent checks. Total capacity and ligand
   are conserved at cleavage. The donor-motif transport eigenvalue changes from
   0.33 to 0.66 on the new ring, so this is not spatial-convergence evidence.
   Activity copying is imposed; one symmetric graph cleavage does not establish
   autonomous identity, biological inheritance or 3D development. The next
   challenge should exchange daughters between opposite signal contexts with
   per-cell readouts and native/sham controls.
   [Graph-cleavage pilot](graph_cleavage_assessment.md).
9. **Daughter exchange preserves relative donor similarity, with plasticity.**
   Both exchanged daughters remain donor-nearer under live ligand and recipient-
   signal replay in all variants/orientations. One replayed profile moves 0.349
   normalized RMS from its donor despite that positive nearness sign, and
   unexchanged cells respond by up to 0.325. Recipient inputs initially reinforce
   donor G directions; opposite neighbor profiles do not establish opposite
   chemical instruction. Thirty-two continuations pass 496 numerical gates and
   2,340 independent checks. Native/sham paths agree bitwise. This supports
   primed profile persistence with network-supported plasticity, not unchanged
   autonomous identity. Next qualify a genuinely opposing instructive signal
   with positive switching controls before interpreting withdrawal/recovery.
   [Daughter-context exchange](graph_daughter_exchange_assessment.md).

10. **Opposing inputs reverse profiles; the numerical correction passes.**
    Both selected daughters meet G/N inversion and opposite-nearer G/N/R/E
    criteria under the bounded and ideal-saturation inputs in every solver and
    orientation. Native/sham retain their original profiles. The original
    32-run assay failed four near-zero ERK log checks. Four separately registered
    BDF reruns tighten only absolute tolerance (1e-12 to 1e-15), reusing the other
    28 trajectories. The composed dataset passes all 616 unchanged numerical
    gates and 3,372 independent checks; all 168 targeted tests pass. Switching
    classifications are unchanged. This qualifies held-input reversal in one
    engineered preparation, not physical cue attainability, autonomous identity
    or recovery. The matched withdrawal follow-up is summarized below.
    [Qualified correction](opposing_input_accuracy_assessment.md);
    [preserved original failure](opposing_input_control_assessment.md).

11. **Induced profiles persist after withdrawal in the coupled network.**
    Maintained and withdrawn branches share the complete challenged time-280
    state. After natural inputs are restored, both daughters retain reversed
    G/N and opposite-nearer G/N/R/E profiles throughout 350–370, in all solver
    and rotation controls. Native/sham retain their original profiles. Profiles
    adjust after release (normalized displacements 0.02985/0.16378), and other
    cells differ from native by up to 0.32394. This supports finite-window
    history dependence, not unchanged profiles or cell-autonomous memory.
    All 175 tests, 600 numerical gates and 2,770 independent checks pass for
    32 continuations. One engineered preparation adds no fresh history or
    shape/experimental validation. Next cross target intracellular state with
    native versus remodeled background to identify the source of persistence.
    [Withdrawal result](opposing_input_withdrawal_assessment.md).

12. **Random-cue formation is numerically qualified after a single-condition refinement.**
    With fixed kinetics and twelve paired random draws, shared transport forms
    in 12/12 at 3% heterogeneity versus local 2/12; zero controls remain uniform.
    Shared endpoints average 18.75% N-dominant and 81.25% coactive, with a
    composition that varies with amplitude. This is not an assigned 50:50 split
    or demonstrated proportion regulation. Four tolerance-refined segments for
    shared 2.5%/seed 11005 resolve the sole transient discrepancy; the other
    580 segments are reused. All formation/profile readouts and population
    summaries are unchanged. All 92 tests, 4,388 numerical gates and 24,417
    independent checks pass on the composed matrix. The original failed dataset
    remains unchanged. The completed cell-number follow-up is summarized below.
    [Qualified matrix](formation_refinement_assessment.md);
    [preserved original result](random_formation_assessment.md).

13. **The transport-context difference persists across 8, 16 and 32 cells.**
    At a 3% random cue, shared formation is 11/12, 12/12 and 12/12 versus local
    1/12, 2/12 and 6/12. Each formed weak-cue local preparation contains only one
    N-dominant cell, so the higher frequency at n32 does not imply population-wide
    differentiation. Shared mean N-dominant fractions are 16.67%, 18.75% and
    19.79%, with all other cells coactive. At 10%, both contexts form in nearly
    all preparations, but the population mixture changes with size. No proportion
    restoration or biological fate validation follows. All 4,524 numerical gates
    and 24,128 independent checks pass; 103 preflight tests passed. The comparison
    evaluates 300 trajectories / 600 segments, with 400 new and 200 reused segments,
    in about 17 minutes. Twelve paired random seed families add zero developmental
    histories. All artifact/source/parent hashes and receipts were rechecked, and
    figures visually inspected. A subsequent post-hoc cue diagnostic and the
    revised next test are summarized below; withdrawal-only removal is demoted.
    [Cell-number assessment](formation_size_assessment.md).

14. **Most shared-pool state selection tracks the imposed reception cue.**
    The evening review's post-hoc gain cut below 0.975 predicts 101/120 population
    counts exactly and misclassifies 25/2,112 shared cell observations. In all 106
    preparations containing N-dominant cells, they are exactly the lowest-gain
    cells. The local cut below 0.938 misclassifies 38/2,112 cells, with 93/120 exact
    counts. These rules were not independently validated, and stronger-cue
    exceptions retain a role for collective ligand coupling. The similar weak-cue
    fractions across sizes largely follow the cue tail; they are not evidence of
    proportion restoration. Zero new integrations were used for this diagnostic.
    The matched cue-timing extension is now complete and reported below.
    [Cue-to-state diagnostic](formation_gain_assessment.md);
    [fixed timing method](cue_timing.md).

15. **Responsiveness to the same finite cue depends on starting chemical state.**
    At n16, the shared 3% cue forms in 12/12 during the initial rise and 1/12 after
    uniform time 100 preconditioning; local 3% changes 2/12→0/12. At 10%, shared
    remains 12/12 but mean N-dominant fraction falls 33.85%→21.88%; local formation
    changes 12/12→8/12. Pulse duration 10 and post-pulse observation 90 are matched,
    with fixed kinetics, full ligand dynamics and the same twelve gain families.
    This is a starting-state effect, not a clock-dependent biological competence
    claim or a universal threshold shift. An independent-reader variable shadowing
    defect falsely failed delayed cue checks. The original failure is preserved;
    a separate corrected reader qualifies the unchanged paths, with zero
    reintegration. All 3,216 gates, 16,801 independent checks and 116 focused tests
    pass. Total scientific execution is 200 new / 200 reused segments in 7.75 minutes,
    zero new developmental histories. The persistent-cue removal follow-up is
    now complete and qualified, as described below.
    [Qualified timing assessment](cue_timing_assessment.md).

16. **Persistent reception differences support partial recruitment, not reliable fraction restoration.**
    After all N-dominant cells are removed, new stable N-dominant survivors appear
    in 10/12 preparations with gains retained versus 1/12 with gains withdrawn.
    Mean per-preparation replacement ratios are 32.92% versus 1.39%; original
    fraction restoration meets the nearest-count criterion in only 1/12 versus
    0/12. Untouched and matched coactive-removal controls produce no new N cells.
    Two coactive-removal controls pass the half-cell criterion without conversion
    or loss, so those passes are rounding tolerance, not active recovery.
    Both policies start from the same maintained-cue time 100 preparation, with
    exact survivor maps, no gain recentering and explicit capacity/ligand removal.
    All 170 new integrations, 3,603 numerical gates and 17,434 independent checks
    pass; 131 focused preflight tests passed. Artifact/source/parent hashes were
    rechecked and the figure inspected. Twelve paired random families add zero
    developmental histories. This is conditional recruitment, not biological
    fate, autonomous identity or demonstrated population regulation. Close this
    matrix; next analyze saved survivor gains and ligand trajectories before
    another simulation. Three review-exposed forecasts remain disclosed.
    [Assessment](persistent_removal_assessment.md),
    [fixed method](persistent_removal.md),
    [protocol](persistent_removal_protocol.json).

17. **Intrinsic noise forms states in identical cells; communication limits the N-dominant fraction.**
    With no imposed cue and chemical-Langevin noise on G/N/R, 96 populations of
    16 identical cells form discrete activity states at system size 1,000 and
    below. Shared-pool N-dominant fractions at time 300 are 14.8%, 31.2% and
    47.2% at sizes 1,000, 300 and 100, moving at most 3 points after time 100.
    A clamped no-communication control on the same noise reaches 44.0%, 96.4%
    and 99.9% and is still rising. At size 100 the shared pool gives 47%
    N-dominant and 46% G-dominant. All six numerical gates and 90 light
    independent checks pass. System size is uncalibrated, one solver was used,
    and no removal test was run, so this is not proportion regulation or a
    biological fate map. Next test removal/recovery under noise; not launched.
    Run by a Claude session at the user's request.
    [Assessment](noise_formation_assessment.md), [method](noise_formation.md).

18. **Under noise, removed N-dominant cells are replaced; excess ones are not shed.**
    From the noise-formed shared-pool populations, removing every N-dominant
    cell at time 100 is followed by conversion of survivors. Mean recovery
    ratios at time 300 are 0.61 at system size 1,000 (still rising) and 1.02 at
    300, where the survivor fraction returns to 28.6%. Single populations
    scatter (44 of 89 within half a cell). With noise off, none converts at
    1,000; at 300, 46 convert without noise versus 285 with noise, with only 31
    cells shared between those sets. Matched coactive removal causes no reversion,
    so the raised fraction persists: correction is one-sided. Gates pass at two
    step sizes; there is only a light independent recount. System size is
    uncalibrated; shared pool only; no addition test or embryo comparison.
    Run by a Claude session at the user's request.
    [Assessment](noise_removal_assessment.md), [method](noise_removal.md).

19. **Added N-dominant cells are not trimmed; coactive hosts turn G-dominant instead.**
    Adding 4 or 8 N-dominant copies to noise-formed shared-pool populations at
    time 100 causes no reversion, stops host recruitment to N-dominant (0, 0
    and 3 cells against 5, 21 and 45 untouched at sizes 1,000, 300 and 100) and
    turns coactive hosts G-dominant (217, 969 and 296 at dose 8). At size 300
    and dose 8 the population ends 53% N-dominant, 44% G-dominant, 3% coactive.
    Adding coactive cells instead raises recruitment. With the removal result,
    compensation runs through uncommitted cells in both directions; committed
    cells do not revert. Gates pass at two step sizes; light recount only.
    System size uncalibrated; shared pool only; no embryo comparison.
    Run by a Claude session at the user's request.
    [Assessment](noise_addition_assessment.md), [method](noise_addition.md).

20. **On the ring, replacement is local and N-dominant cells brought together revert.**
    Removing every N-dominant cell from noise-formed ring populations and
    closing the ring gives a recovery ratio at time 300 of 0.71 at size 300
    (still rising) and 1.03 at size 100. Untouched, neighbours of N-dominant
    cells almost never convert; after removal they convert at the same rate as
    distant cells, so the registered locality criterion is not met although
    the excess over untouched is next to the gaps (post hoc). Coactive removal
    makes original N-dominant cells revert (25 of 328 and 79 of 272), mostly
    those that gained an N-dominant neighbour (post hoc; refined by item 21 to
    cells with N-dominant cells on both sides). This qualifies item 19. Gates
    pass at two step sizes; light recount only. System size uncalibrated; the
    closing rule is a modelling choice. Run by a Claude session at the user's request.
    [Assessment](noise_ring_removal_assessment.md), [method](noise_ring_removal.md).

21. **A pair of N-dominant neighbours is stable on the ring; contact alone does not cause reversion.**
    Inserting an N-dominant copy beside an isolated N-dominant host loses a
    pair member in 0 of 93 (size 300) and 2 of 95 (size 100) populations, the
    same as inserting it apart. The registered reversion criterion is not met
    and the forecast was wrong. Neighbours of inserted N-dominant cells turn
    G-dominant at size 100. Post hoc, the reversions in item 20 were cells
    flanked by N-dominant cells on both sides (25 of 44 and 76 of 124, against
    3 of 236 with one such neighbour); item 22 tests this prospectively.
    One gate failed: site choice differs between step sizes in four
    populations; the primary readout is equal at both. Light recount only.
    Run by a Claude session at the user's request.
    [Assessment](noise_ring_addition_assessment.md), [method](noise_ring_addition.md).

22. **An N-dominant cell enclosed by N-dominant cells reverts on the ring.**
    With an N-dominant copy inserted on each side, the host leaves the
    N-dominant band in 56 of 93 (size 300, still falling) and 88 of 95 (size
    100) populations by time 300; with the same copies giving it one
    N-dominant neighbour, or with coactive cells on both sides, in none. The
    lost member is the middle cell. Registered criterion met at both sizes;
    all gates pass at two step sizes; light recount only. With items 20 and
    21: the ring supports recruitment after removal and loss of N dominance
    after enclosure; this does not establish a common target fraction. System
    size uncalibrated; a ring has two neighbours per cell, so the embryo
    counterpart of "enclosed" is untested.
    Run by a Claude session at the user's request.
    [Assessment](noise_ring_enclosure_assessment.md), [method](noise_ring_enclosure.md).

23. **Enclosure response passes its conditional timestep/boundary check.**
    All 37 registered gates and 718 independent checks pass in 14.1 minutes.
    From identical saved starts/sites, enclosed hosts leave the N-dominant band
    in 17/24 at noise scale 300 and 23/24 at 100, identically at clipped steps
    0.0025/0.00125/0.000625 and reflected step 0.000625. All three controls have
    zero host losses. Final individual host bands also agree across executions;
    most affected hosts become coactive rather than G-dominant. Finest clipped
    fraction differences are at most 0.002315 and mean normalized host G/N
    differences 0.000321; boundary-policy differences are similarly small.
    Historical replay is exact; ligand budgets pass. All 21 manifested files
    and source/parent hashes were rechecked, the audit rerun, and figure inspected.
    This qualifies the response on 24 reused preparations, not the initial
    stochastic formation, physical noise law, biological identity or a regulated
    target fraction. Close this numerical matrix. Next distinguish deterministic
    destabilization from noise-assisted escape using matched ligand-input and
    noise-withdrawal controls; no new simulation is launched by this assessment.
    [Assessment](noise_enclosure_numerics_assessment.md),
    [method](noise_enclosure_numerics.md),
    [fixed protocol](noise_enclosure_numerics_protocol.json).

24. **Enclosure loss depends on ongoing system noise; host input replay transfers the response.**
    The completed study passes all 16 numerical gates and 233 independent checks
    in 17.9 minutes, using two CPU workers and the same 24 reused preparations.
    Natural enclosed host loss is 17/24 at noise scale 300 and 23/24 at 100 with
    ongoing noise, versus 0/24 after global noise withdrawal. One-sided,
    untouched and coactive-neighbor controls have zero losses. One-sided input
    prevents the enclosed response; enclosed input reproduces it in a one-sided
    host. Both timesteps agree, with exact parent and self-replay. Actual ligand
    remains dynamic and conserved. Most affected hosts become coactive.
    Exact donor tracking follows from the imposed model: identical host state,
    input and noise give identical host trajectories. Replay is a model-internal
    mediation control, not an independent discovery of a contact-sensing pathway.
    Global withdrawal also changes the ligand history, so host noise versus
    surrounding-cell/input noise is crossed conditionally in item 25. This does not establish
    indefinite stability, biological identity or proportion regulation.
    Close this matrix. Next cross host noise on/off with the same noisy versus
    noise-free input histories; qualify any replay sampling before interpretation.
    No new job is launched by this review.
    [Assessment](noise_enclosure_mechanism_assessment.md),
    [method](noise_enclosure_mechanism.md),
    [fixed protocol](noise_enclosure_mechanism_protocol.json).

25. **Host noise and supplied signal history provide distinct conditional routes.**
    The crossover passes all 16 numerical gates and 630 independent checks in
    6.9 minutes. Enclosed host losses (scales 300/100) are 17/24 and 23/24 with
    noisy input plus host noise, 19/24 and 13/24 with noisy input and host noise
    off, 23/24 and 24/24 with noise-free input plus host noise, and zero with
    both noise-free. Thus neither ongoing host noise nor a noisy reference
    history is universally required in the conditional probes. Effects are
    nonadditive; one-sided responses remain small. Both steps give identical
    individual bands and mechanism decisions, with exact reference/diagonal
    replay and passing ligand budgets. All 24 manifested files and source/parent
    hashes were rechecked, the audit rerun, and figure inspected.
    Off-diagonal probes often become G-dominant while natural noisy references
    mostly become coactive. Probes cannot feed back into their input; noisy
    histories include the donor host's own transition, and differ in mean/drift
    as well as fluctuations. This is not a neighbors-only noise mechanism or
    a differentiation rate in coupled tissue. Same 24 reused preparations, no
    new developmental histories or biological identity validation.
    Close this matrix. The saved timing follow-up is complete in item 26.
    No new integrations were needed for that follow-up.
    [Assessment](noise_host_input_cross_assessment.md),
    [method](noise_host_input_cross.md),
    [fixed protocol](noise_host_input_cross_protocol.json).

26. **Timing separates early signal differences from a late feedback-related decline.**
    The exploratory saved-data analysis is complete: ten manufactured tests and
    all 17,924 independent reconstruction checks pass, with zero integrations.
    Using joint timestep intervals, a noise-free probe departs before its noisy
    donor in 12/24 paired preparations at each noise scale; primary reverse
    counts are zero. The remaining pairs are censored or overlapping. Input
    divergence is often early, but its order depends on marker/dwell choice.
    Input falling below its starting value follows donor departure in all
    17/17 and 23/23 jointly observed primary pairs at scales 300/100; seven and
    one are censored. Thus replay is not solely a consequence of a completed
    donor transition, although donor molecular feedback can start before that
    categorical event. Six primary event times differ across steps, up to nine
    units; sensitivities include one presence disagreement and a 44-unit marker
    discrepancy. Interval unions preserve this uncertainty; exact onset times
    are not qualified. Same 24 reused preparations, zero new histories, no
    causal initiation or autonomous identity claim. Both figures inspected;
    all 15 manifested files and pinned hashes verified. Close this analysis.
    Next candidate: register early-only versus late-only input replay with
    full-history/noise-free controls before integration. No new simulation
    launched by this analysis.
    [Assessment](noise_transition_timing_assessment.md),
    [method](noise_transition_timing.md),
    [fixed protocol](noise_transition_timing_protocol.json).

27. **First-half reference input can leave a retained conditional response.**
    The fixed-midpoint window test completes in 6.9 minutes; all 19 numerical
    gates and 1,751 independent checks pass, following 21 preflight tests.
    Enclosed losses at 300 (scales 300/100) are 19/24 and 13/24 full-noisy,
    zero noise-free, 17/24 and 14/24 early-only, and 8/24 and 1/24 late-only.
    Early-only versus late-only resolves at both scales. Both have 100 units
    of noisy input, but early-only has a 100-unit noise-free chase at the final
    readout; late-only is on exposure. All 14 early-only enclosed departures
    at the switch are outside at the final readout at each scale; their final
    departures are G-dominant. Conditional probes cannot change reference
    secretion, so this does not establish fully coupled or autonomous memory.
    Individual bands and contrast decisions agree between steps; controls and
    pre-switch shams are exact, ligand budgets pass. All 25 manifested files
    and pinned hashes verified, read-only audit repeated and figure inspected.
    Same 24 reused preparations, zero new developmental histories. Close this
    matrix; next candidate is a matched control restoring host-to-ligand feedback
    from the same probe state, with initialization/source matching registered
    before integration. No new follow-up
    launched by this assessment.
    [Assessment](noise_input_window_assessment.md),
    [Method](noise_input_window.md), [protocol](noise_input_window_protocol.json).

28. **Restored secretion changes strict G dominance but retains graded G bias.**
    The matched host-source comparison completes in 4.2 minutes; all 19 numerical
    gates and 382 independent checks pass, after 32 focused preflight tests.
    Enclosed G-dominant counts at 300 fall from 17/24 and 14/24 under source
    replay to zero with own secretion restored (inherited scales 300/100).
    Outside-N counts remain 15/24 and 14/24. All fourteen original enclosed
    departures remain outside N at both later readouts, mostly as Other.
    Initially G-dominant hosts retain mean normalized g/n of 0.796/0.113 and
    0.790/0.119: just beyond strict G cutoffs, far from native N profiles.
    Do not call this identity erasure or a new Other identity. Local production
    becomes tiny; saved rate diagnostics show inward neighbor exchange nearly
    balancing ligand loss. Same starts and full dynamic ligand; only host source
    rule differs. Individual bands/effect flags agree between steps; controls,
    source mapping and budgets pass. All 24 manifested files and pinned hashes
    verified, audit rerun and figure inspected. Same 24 reused families, zero
    new developmental histories. Close the source matrix. Next candidate is
    a coupled steady-state/root and Jacobian stability check of native versus
    restored endpoints, before another long run. No new follow-up launched.
    [Assessment](host_secretion_feedback_assessment.md),
    [Method](host_secretion_feedback.md), [protocol](host_secretion_feedback_protocol.json).

29. **Noise-free threshold scan: the enclosed host sits at the one-cell turning point and is held there by coupling (Claude session, 13 November).**
    `enclosure-fold-v1`, registered before the sweeps; 17 gates and both correspondence
    checks pass. One cell at constant input loses its N-dominant state at input 0.103155
    and keeps a G-dominant state down to 0.0533. On the ring, a host with both neighbours
    N-dominant has input 0.10310 at the reference conductance (0.055% below threshold),
    stays within 1% of it from 0.775 to 1.2 times the reference, and is not lost anywhere
    from 0.25 to 2.0: below about 0.95 it passes the threshold smoothly with falling N
    and falling input. With 3, 4 or 6 neighbours all N-dominant and the same per-edge
    conductance the margin is 6.0%, 4.7% and 9.4%. Most of my forecast was wrong (I
    expected deterministic loss within 10% below the reference). Deterministic,
    idealised, one preparation path. [Assessment](enclosure_fold_assessment.md).

30. **Stable regulatory alternatives exist; progenitor exit remains unexplained.**
    The fixed-kinetics state map qualifies after 29 tests, 8 numerical checks,
    68 independent checks and 394 coverage/pairing checks. Reference coefficients
    support stable two-profile N/G allocations from 7/9 through 14/2, including
    8/8; this is existence, not a uniquely selected ratio or formation. The
    endogenous coexpressing uniform root remains stable on shared, ring and
    matched-exchange degree-six preparations. Small perturbations decay there.
    All 384 actual native/restored endpoints are near stable coupled roots;
    15/24 and 14/24 enclosed pairs retain distinct equilibria (inherited labels
    300/100), with 0/24 and 1/24 one-sided pairs. Both parent timesteps reach
    the same corresponding roots. These are the same 24 reused families,
    not new histories or autonomous identities. Mixture discovery remains
    finite and coverage-incomplete. Four verified folds distinguish branch
    loss from band crossing. The first attempt's source-archive failure is
    retained; its repaired replay reproduces scientific files exactly. Close
    the enclosure/source matrix; next specify a bounded formation trigger
    from the coexpressing progenitor before division. That follow-up is
    reported below.
    [State map and limits](identity_state_map_assessment.md).

31. **Formation is partial and transport-dependent at fixed regulatory kinetics.**
    Starting at the stable coexpressing root, larger mean-preserving initial
    heterogeneity produces N/coactive mixtures in 24/24 random preparations
    on shared, ring and degree-six contexts. Initial-only perturbations do
    not produce the declared opposing N/G pattern. With the stronger tested
    fluctuations (Omega100) stopped at 100, opposing patterns persist at
    100/150/200 in 17/24,19/24,18/24 shared-pool preparations at the three
    initial amplitudes, versus ring 1/24,2/24,5/24 and degree six zero. Most
    preparations retain coexpressing cells; complete two-band resolution is
    rare. All 51 numerical and 688 independent checks pass after 17 preflight
    and 3 synthetic readout tests. All retained-preparation/effect decisions
    agree across timesteps. Post-outcome comparison matches all shared-pool
    endpoints to the earlier stable-state catalog within 2.35e-4. These are
    24 new paired random preparations, not new zygote histories or autonomous
    identities. Close the fluctuation matrix. The common-state transport
    follow-up is reported below, before opposing-instruction identity
    challenges or division.
    [Formation assessment](progenitor_formation_assessment.md).

32. **Established G profiles also depend on transport context; one numerical
    gate remains open.** The common fine donor at 100 seeds all three contexts
    and both steps for all 24 preparations. Of 17 source opposing patterns,
    shared mixing retains 17, the ring 3 and degree six 0. All 147 source N
    cells remain N; of 66 source G cells, the ring converts 44 to coactive and
    11 to N, while degree six converts all 66 to coactive. Weaker donor-group
    separation persists, so this is not general homogenization. BDF/Radau and
    both Euler steps agree on every cell-band and effect decision; 1,303
    independent reconstruction checks pass. Nevertheless, the registered
    coarse full-path reference error is 0.003054 against a 0.002 limit:
    164/165 numerical checks pass, and the study is **completed/unqualified**.
    No retrospective threshold change or extra integration repairs it.
    Next address that transient error in a separate bounded numerical check;
    no new biological matrix or division follows automatically.
    [Crossover assessment and limits](progenitor_transport_crossover_assessment.md).

33. **The separate crossover timestep check qualifies the same context effect.**
    Steps 0.000625/0.00125 pass the unchanged 0.002 reference-path limit with
    errors 0.0007500/0.0015089. All 456 numerical gates and 1,429 independent
    checks pass; the new coarse arm replays the old fine arm bitwise. All
    adaptive references are reused by hash. Retention remains 17/24 shared,
    3/24 ring and 0/24 degree six, with no band/effect disagreement against
    BDF/Radau. This qualifies the new registered pair and does not change
    the original failed study's status. No new condition, fit or zygote
    history is added. The authorized next step is an effective receptor
    instruction followed by withdrawal, with matched maintained-cue controls.
    [Accuracy result](progenitor_crossover_accuracy_assessment.md).

34. **Effective global instruction resets profiles without restoring their
    original allocation in the recorded window.** All 240 trajectories,
    495 numerical gates and 5,339 independent reconstruction checks pass after
    40 preflight tests. Low reception switches 89/89 source G targets to N
    (22 eligible preparations); high reception switches 147/147 source N
    targets to G (24 eligible preparations). Maintained controls sustain both
    responses. Neither direction recovers its source profile at both later
    readouts, nor retains the opposite band at both. All cells are coexpressing
    by elapsed 150; sham preserves every source band. Endpoints still evolve,
    so this is not an asymptotic or irreversible-memory claim. The global cue
    also changes every target's surroundings. The same 24 preparations are
    reused; no new zygote histories. Close the pulse battery and compare
    formation under explicit baseline-matched feedback interventions, without
    tuning noise, doses or chase duration.
    [Challenge result](formed_profile_challenge_assessment.md).

35. **Two baseline-matched feedback interventions eliminate opposing-profile
    formation through different outcomes.** Intact retains 17/24 opposing
    preparations through 100/150/200; constant secretion and constant direct
    self-activation each retain 0/24. Final nested N/G/coactive counts are
    147/89/148, 358/0/26 and 0/0/384. Every intact preparation still contains
    coactive cells. Both paired retention contrasts are +0.7083±0.09478 SE,
    resolved under the fixed rule at both steps. All 53 producer gates,
    319 independent checks and 54 independent numerical checks pass after
    47 combined preflight tests. No band/retention disagreements; the intact
    coarse baseline replays the parent fine arrays/counters bitwise.
    Constant secretion keeps F at its matched equilibrium here; the
    self-activation intervention retains other feedback loops. Both change
    drift/noise away from the starting root. This is a bounded equation-level
    result, not universal necessity, complete differentiation or biological
    identity. Same 24 reused preparations, zero new zygote histories.
    [Feedback result](formation_feedback_control_assessment.md).

36. **Mature profiles tolerate one conservative 16→32 partition.** All 144
    continuations, 3,532 producer gates, 9,395 independent checks and 3,532
    independently reconstructed numerical gates pass after 44 preflight tests.
    All 384 maternal families retain their profile criterion at 50/100 in
    undivided, copied and equal-amount/unequal-capacity arms; both daughters
    retain it in divided families. All 20 source-opposing preparations remain
    opposing (20/24 primary, 20/20 eligible). The source at 200 has 20 opposing
    cases; 17/24 was the earlier three-mark retention criterion. Equal amounts
    in 0.45/0.55 capacities perturb G/N/R concentrations by +11.11%/−9.09%
    and raise initial secretion by about 5.78%, yet maximum daughter-window
    RMS distance from undivided is 0.0006284. Dynamic scalar ligand, original
    budget origin, per-mother amounts and every-daughter copy controls pass.
    This is transmitted-profile robustness in the same context, not identity
    emergence during division or autonomous inheritance. Same 24 reused mature
    preparations; zero new histories. Close mature partition tests. The
    registered formation follow-up is assessed below; the earlier
    [unregistered design](growing_profile_formation_draft.md) is historical.
    [Partition result](profile_partition_assessment.md).

37. **Partial profiles form across one prescribed division during fluctuations.**
    All 109 producer gates, 888 independent checks and 109 reconstructed
    numerical gates pass after 52 combined preflight tests. The division arm
    retains capacity-opposing profiles at 100/150/200 in 24/24 preparations,
    versus 17/24 undivided, at both steps. Five pre-event-window patterns
    persist in both arms; among 19 initially non-opposing preparations, new
    retained formation occurs in 19/19 versus 12/19. The paired effect is
    +29.17±9.48 percentage points SE and passes the registered rule. There are
    no categorical step disagreements, and both undivided paths replay the
    previous intact baseline bitwise. Final capacity coexpression falls from
    38.54% to 14.08%, but remains present in 20/24 divided preparations.
    Total capacity and ligand budgets are conserved through the time-50
    0.45/0.55 split. The smaller daughters have stronger concentration noise;
    this does not isolate a pure division effect. The uniform root remains
    linearly stable, so added cell count does not create a linear Turing
    instability in this shared-pool model. Same 24 reused preparations,
    zero new zygote histories. Close this bounded comparison; spatial growth
    needs a declared conservative contact/ligand mapping. Autonomous identity,
    multigeneration inheritance and full developmental mechanics remain open.
    [Formation result](growing_profile_formation_assessment.md),
    [method](growing_profile_formation.md).

38. **Local communication supports formation through the combined division intervention.**
    All 278 producer gates, 2,976 independent checks and 278 reconstructed
    numerical gates pass after 56 combined preflight tests. On the declared
    conservative periodic ring, retained capacity-opposition is 22/24 divided
    versus 1/24 undivided; local pre-event opposition is 0/24, so these are new
    formations and there are no eligible maintenance cases. Hash-pinned shared
    controls remain 24/24 versus 17/24. The local division gain is
    +87.50±6.90 percentage points SE; its excess over the shared gain is
    +58.33±11.91 points, both resolved. The local/shared divided difference
    −8.33±5.76 points is unresolved, not equivalent. Preparation-level decisions
    agree across steps, but one daughter reaches opposite N/G profiles at
    150/200; exact cellwise selection is unresolved. Coexpression remains in
    all local preparations and occupies 21.95% of divided final capacity.
    Division conserves amounts and total capacity while changing concentration
    noise and transport distances. Both local uniform-root spectra are stable.
    The coarsest alternating heat-flow mesh pair is not second order; finer
    pairs approach second order. No regulatory spatial-convergence claim.
    Same 24 reused chemical preparations, zero new zygote histories or 3D
    mechanics. Close this matrix; separate noise/capacity from transport
    remeshing before attributing the effect to a mechanism.
    [Local formation result](growing_local_formation_assessment.md),
    [method](growing_local_formation.md).

39. **Both noise scaling and the transport intervention contribute to formation.**
    The registered four-arm division factorial passes 53 preflight tests,
    176 producer numerical gates, 2,079 independent checks and 176 reconstructed
    gates. All arms divide at 50; retained opposition is 22/24 with geometric
    transport/capacity-scaled noise, 11/24 with either single control and 0/24
    with both controls. All pre-event opposition flags are zero, so every
    preparation is formation-eligible and none is maintenance-eligible.
    Four simple effects are each +45.83 percentage points, SE 10.39 or 12.01;
    all resolve at both steps. Interaction 0.00±14.74 points remains unresolved,
    not evidence of independence. Final-only opposition is 24/20/17/1, distinct
    from retention. Primary capacity-based outcomes agree across timesteps,
    but 16 band mismatch entries include substantial daughter-profile alternatives.
    Coexpression persists in every preparation in every arm. The parent-rate
    transport control is conservative and deliberately non-geometric; unit
    noise has copied-state family variance 0.505 of maternal. Three new
    continuations reuse exact prefixes and baseline; eight reused/lifted
    reference rows avoid new adaptive solves. Deterministic parent copy error
    is 5.04e−16 and geometric replay exact. No new growing uniform-root modes,
    zygote histories, biological calibration or autonomous identity. Close
    this factorial; the specified model contributions are resolved at the
    aggregate level, while exact daughter selection remains sensitive.
    [Mechanism result](division_mechanism_assessment.md),
    [method](division_mechanism.md).

40. **Effective local instruction rewrites profiles without restoring the original allocation.**
    A separate full-matrix accuracy confirmation passes 23 overlapping
    preflight tests, 1,935 producer gates, 28,986 independent checks and 1,935
    reconstructed gates. Both local cues switch their common preselected
    target in 24/24 preparations; stable sham and maintained-cue efficacy are
    also 24/24 in both directions. Recovery at both later windows is 0/24.
    Low G→N remains opposite in 24/24; high N→G remains opposite in 16/24,
    coexpressing in 2/24 and Other in 6/24. The latter eight are unresolved,
    not additional identities. Target flags agree across both source clocks;
    nonselected cell 8 in preparation 11 retains a large source-profile difference.
    Unforced neighbors change chemically, including indirect band changes in
    12/24 low and 15/24 high preparations at the final window. The original
    480-case run remains failed at 2.23e−6 path error; the registered tighter
    repeat reaches 1.03e−8 without changed acceptance limits or outcomes.
    Same 24 reused preparations, fixed 32-cell ring, full local ligand, zero new
    histories or ongoing mechanics/division. This is finite-window plasticity,
    not autonomous identity, irreversibility or a matched localization effect.
    Close this assay and its one confirmation; no dose, target or horizon
    expansion. [Challenge result](local_profile_challenge_assessment.md),
    [method](local_profile_challenge.md).

41. **Formed profiles occupy regenerated intracellular attraction basins.**
    The bounded 2,304-case isolated-cell battery qualifies after 20 preflight
    tests, 6,926 producer gates and 365,148 independent checks. All 24 selected
    pairs meet the strongest common-input memory/response criterion at both
    inherited sources; R/E reset also recovers both profiles. Native dominant
    production is approximately 183–203 initial amounts by 200. Autocrine,
    blocked and no-autoactivation native pairs all merge to one stable root
    per context, with 0/24 retaining the paired memory criterion. The ablation's
    pulse-return flag remains failed because unperceived ligand misses the
    full-state settling limit, despite intracellular return; this is not
    reprogramming. Read-only repeat and false-count rejection pass. This locates
    conditional memory in formed states, not signal-independent identity or a
    newly discovered multistable architecture. Close the battery without
    expanding doses or times; the next distinct question is survival through
    movement/division with restored full local signaling and matched common-input
    controls. [Assessment](intrinsic_memory_assessment.md),
    [registered method](intrinsic_memory.md).

42. **Selected profiles survive conservative division with full local signaling.**
    All 768 trajectories/3,072 segments finish in 338.58 s. Eighteen preflight
    tests, 4,624 producer checks, 456,063 independent checks and 14 independent
    numerical gates pass; read-only repeat and false-count rejection pass.
    Every selected descendant in all 24 preparations retains its original
    profile, regenerates it and meets the mother-agreement criterion at both
    sources, in common/local and sham/pulse arms. Local divided new dominant
    production is 134–171 post-event initial amounts; maximum late mother GN
    distance is 0.02630 <0.05 and pulse–sham GNRE distance 8.57e−6 <0.01.
    The strongest joint criterion is 24/24 under common input and 21/24 locally.
    Local preparations 11/16/19 have unresolved challenge contrast, not lost
    memory. Individual N-family pulse responses are unresolved throughout;
    do not claim effective N-cue recovery. Opposite G/N pulse gains do not test
    identical-stimulus functional differences. Only two preselected families
    per preparation are assessed for identity, not all 64 cells. Same reused
    chemical preparations, zero new zygote histories, no 3D mechanics/movement.
    This extends conditional intracellular memory to one graph division, not
    closed-cell self-sufficiency or multigeneration biological inheritance.
    Close the fixed battery without dose/time/kinetic rescue.
    [Assessment](division_memory_assessment.md), [method](division_memory.md).

43. **Unselected progenitors form and transmit distinct regulatory choices.**
    The preregistered fresh-identity battery qualifies with 13/24 preparations
    meeting its strongest conjunction at both source clocks and both solvers,
    above the fixed six-preparation evidence floor. Noise-off controls form no
    opposing profiles. Eleven failures lack sufficient stable G origins, rather
    than losing memory in eligible lineages. All 143 stable N and 50 stable G
    mothers' descendants retain, regenerate and inherit their profiles in all
    three common-input environments. Both adverse challenges now resolve
    individually: G-low 0.02699 and N-high 0.01876 >0.01, while naive controls
    choose the input-favored profile. After the last birth, new dominant-marker
    production is 67.50–82.50 actual post-birth amounts in the primary fine-source
    Radau analysis; inherited production counters are subtracted for this
    descriptive measure. All 588 adaptive paths/2,352 segments complete in
    496.74 s including formation and summary. Thirty-three preflight tests,
    74 source-only checks, 7,107 producer checks, 459,862 independent checks and
    18 independent numerical gates pass; path/window errors are 4.62e-9/1.89e-9.
    Read-only repeat and specific false-count rejection pass. This supports
    autonomy of regulatory state choice under supplied input through two
    prescribed divisions, not closed isolation or autonomous biological identity.
    Coexpressing cells remain plastic and no new zygote/3D trajectory is tested.
    Close the fixed battery. The endogenous-support follow-up below distinguishes
    these idealized controls from natural reception without promoting either
    to moving-tissue evidence.
    [Assessment](fresh_identity_assessment.md), [method](fresh_identity.md).

44. **Endogenous shared support preserves choices; local support limits them.**
    All 784 paths / 3,920 segments complete in 533.94 s with four single-thread
    CPU workers. Twenty-nine preflight tests, 729 source-only checks, 15,704
    producer checks, 723,872 independent checks and 21 numerical gates pass.
    All 19 scientific files are frozen; both source clocks and solvers agree
    on every registered family, preparation and challenge decision. The full
    conjunction passes in 13/24 common and shared preparations, 0/24 local
    and rewired. Shared endogenous secretion generates about 16.5 transfer
    ligand amounts, and actual post-last-birth marker production is about
    67.5–82.5 birth amounts. All stable 143 N / 50 G source families retain,
    regenerate and inherit under shared support. Local divided G counts are
    11/50 regenerated retention and 2/50 inheritance; the latter also requires
    a stable undivided reference. Among local-stable divided G families, 8/11
    receive effective rewiring challenges and 4/8 recover their original band
    and local-reference proximity late. This descriptive recovery does not
    pass registered return, which requires retention during exposure too.
    Same 24 raw fresh preparations, no new zygotes, movement or growth. Evidence
    supports intracellular choice under population-generated support, not
    closed-cell self-sufficiency or complete biological identity. Close the
    fixed battery; no post-outcome transport/kinetic rescue.
    [Assessment](endogenous_identity_assessment.md), [method](endogenous_identity.md).

45. **Communication formation and local-loss mechanisms complete together.**
    All 49 preflight tests, 51 source-only checks, 298 formation gates,
    18 causal gates and 543,456 independent reconstruction checks pass.
    Four single-thread workers finish the producer in 475.56 seconds;
    28 scientific files are frozen. Shared formation exceeds local, autocrine
    and fixed-input by the registered preparation-level effect rule. The
    two local successes (16/17) do not resolve local versus autocrine.
    Mean/floor receptor interventions each protect the 44 G origins lost
    under native local support and restore 13/24 eligible preparations;
    all clocks and solvers agree on these outcomes. Mean replay's conversion
    of all coexpressing sources prevents a whole-population preservation
    claim. The earlier fold-crossing diagnostic is descriptive: five origins
    cross and later retain. Floor rescue concerns the altered low-input
    history over the full continuation, not a proven exact switching fold.
    Formation qualification remains aggregate, with three intermediate
    autocrine band disagreements and substantial individual path differences.
    Close both fixed comparisons without a rescue sweep. A future formation
    replay would need to separate time-varying common input from endogenous
    coupling. [Assessment](communication_identity_assessment.md),
    [frozen method](communication_identity.md).

46. **Temporal input supports formation; contact restoration supports recovery.**
    Both fixed comparisons complete in 502.47 s. All 31 preflight tests,
    252 source-only checks and 497,193 independent reconstruction checks pass;
    32 scientific files remain frozen. Cross replay gives 15/24 retained
    opposing preparations versus 13/24 closed shared and 0/24 fixed input.
    Cross-minus-closed +0.0833 (pair-cluster SE 0.1036) is unresolved across
    12 independent pair clusters; cross-minus-fixed +0.625 (SE 0.125) resolves.
    One crossed cell has three window-band discrepancies and maximum normalized
    window-mean G/N difference 0.707; aggregate acceptance does not establish cellwise
    convergence. The fixed prefix risk set contains eight G families in seven
    preparations, with no eligible N. Restoration gives four regenerated
    family returns and three preparation successes (8, 10, 23), identically
    with and without the second birth; maintained rewiring gives none.
    Conditional restoration +3/7 (SE 0.2020) narrowly meets the operational
    effect rule, while all-24 prevalence +3/24 (SE 0.0690) does not. Five G
    families recover their band, but only four meet sham proximity too.
    No eligible family had acquired strict N during the challenge; recovery
    from G-to-C/Other loss is not reversal of an opposing identity. No new
    chemical cohort, zygote history or physical motion is added. Read-only
    audit repeat is identical except for elapsed time, both exact false-count
    challenges are rejected, and original artifacts remain unchanged. Close both
    comparisons without rescue conditions, then proceed to the bounded
    growing-population challenge and independent-cohort test.
    [Assessment](identity_feedback_recovery_assessment.md),
    [method](identity_feedback_recovery.md).

47. **Actual instruction rewrites a regulatory choice during division.**
    The bounded growth-and-challenge comparison is complete and read-only
    verified: 43 tests, 48 source checks, 22,214 producer gates and 412,668
    independent checks pass; 27 scientific files remain frozen. All 768 paths /
    2,304 segments complete in 524.84 s. Fine-step pre-cue opposing formation
    is 12/23/1/19 of 24 for shared-undivided/shared-growing/local-undivided/
    local-growing; the last is 20 at the coarse step. Prefix G targets are
    21/24/8/24, verified instructions and persistent regenerated N are
    21/24/6/24; G recovery is zero in every arm. Local-undivided shams 6 and 12
    also lose G, so their opposing responses are not cue-caused switches.
    Every verified switch persists, but all-24 yield differences include
    target availability and sham stability. Local-growing has 12 prefix band
    discrepancies and maximum normalized window-mean G/N difference 0.955;
    selected-target response/effect decisions agree, not all-cell trajectories.
    Local context alignment in 22/24 growing preparations is descriptive.
    Birth at 125 precedes formal N verification at 150: established-N
    inheritance is not proved. Three BDF warnings retain an unresolved cause;
    saved accepted/sampled states and solver gates pass. The audit repeat is
    identical except for time, both exact false-count challenges are rejected,
    and original artifacts/parents remain unchanged. Close the fixed cue and
    repeat with independent chemical streams; no new zygote histories or
    physical motion are added here.
    [Assessment](growing_identity_challenge_assessment.md),
    [method](growing_identity_challenge.md).

48. **The independent chemical cohort repeats persistent reprogramming.**
    All 24 new chemical realizations use new streams with unchanged kinetics,
    controls and criteria. The 61-check source precheck, 43 preflight tests,
    22,214 producer gates and 412,746 independent checks pass; 27 files remain
    frozen. All 768 paths / 2,304 segments complete in 500.75 s. Pre-cue
    opposing formation is 11/22/1/16 of 24 for shared-undivided/shared-growing/
    local-undivided/local-growing, with the same IDs at both source clocks.
    G targets are 20/24/5/24; verified instructions and persistent regenerated
    N are 20/24/4/24, with zero raw or full G recovery. Local-undivided sham19
    becomes Other, so its pulse response fails the registered causal-switch
    criterion. Every verified instruction persists. Both growing contexts
    therefore reproduce 24/24 persistent selected-target responses, while local
    formation changes from 19/24 to 16/24. No pooled or equivalent-rate claim
    follows. Shared/local growing have 2/7 prefix band discrepancies, with
    maximum normalized window-mean G/N differences 0.0363/0.588; selected-target
    response/effect decisions agree, not all-cell trajectories. Local alignment
    23/24 remains descriptive. The +0.8333 local growing yield and +0.6667
    interaction include availability and sham stability, not pure memory effects.
    Four BDF warnings have unknown cause, with all saved accepted/sampled states
    finite and numerical gates passing. The 330.05-s solve-free verification
    repeats the audit exactly except for time, rejects both exact false counts,
    and preserves all three complete parents. Close this bounded comparison;
    restored reception need not restore the same physical ligand environment.
    This is coupled-system state persistence, not isolated-cell autonomy,
    established-N inheritance or new 3D development.
    [Independent assessment](independent_growing_identity_assessment.md),
    [registered method](independent_growing_identity.md).

49. **Instruction can be stored conditionally, transmitted after establishment and rewritten in reverse.**
    The fixed three-panel battery reuses the second cohort's 24 chemical
    preparations, with IDs 0–5 fixed for the inheritance panel. All 1,440 paths /
    2,496 recipient segments finish in 1,045.92 s; 39 preflight tests and
    47,569 producer gates pass, with 41 scientific files frozen. Independent
    reconstruction passes 227,952 checks in 340.38 s;
    solve-free verification takes 589.78 s, reproduces the
    audit, rejects both exact private false counts and preserves all four
    parent inventories. Selected categories agree across source clocks/solvers.
    Under each common evolving donor history, selected G/N choices remain
    distinct and regenerate in 24/24 per context. This is conditional
    intracellular memory; the supplied donor is not an isolated-cell test.
    Both selected profiles pass pre-birth establishment and regenerated strict
    retention through 64→128 in 6/6 per context and birth condition. Native local G
    matches the no-birth profile in only 5/6: preparation 4 reaches normalized
    distance 0.01165, despite retaining G. Donor-matched birth gives 6/6 proximity.
    Reverse instruction switches N→G in 24/24 per context; G persists in 24/24
    shared and 21/24 local, with zero registered N recovery. Local 13/15/17
    remain mixed or unresolved. These are rewritable selected regulatory
    choices, not complete differentiation, calibrated biological inheritance,
    signal independence or new histories. Experimental prediction still lacks
    four mapping inputs; general free multicell mechanics remains unqualified.
    Close this battery without a dose, seed or horizon rescue.
    [Assessment](identity_next_assessment.md), [frozen method](identity_next.md),
    [external gates](identity_next_external_gates.md).

50. **The free four-cell rim and settling failures are measurement artifacts (Claude session, 14 November).**
    Saved-state test `rim-force-balance-v1` on the six full-clock paths, no new
    trajectories. Actual constrained rim force is at most 0.0020 (limit 0.01);
    a quadratic-fit rim residual is 0.300/0.079/0.031 on meshes 6/9/12, within
    the original 0.40/0.25/0.18 limits and converging, whereas the raw
    one-triangle readout is first order even on exact geometry. Speed with
    mesh sliding removed is 4–6e-6 L against 1e-4. The old panels stay failed;
    the fitted-angle trend gate is not addressed. A prospective panel needs an
    unseen preparation, since rerunning this one reproduces the same paths.
    [Assessment](rim_force_balance_assessment.md), [method](rim_force_balance.md).

## Unresolved objectives and external inputs

**Identity measurement milestone, 11 November:** the threshold-free ordinal
MEK-inhibition response is measured in the four reused early litters. Treated
NANOG is higher and GATA6 lower in all four; equal-litter superiority
probabilities are 0.67669/0.73043. Raw-marker and duplicate-removal sensitivities
retain the directions. This qualifies a descriptive readout, not a model-to-data
map: observation error, initial states, physical clock and effective inhibition
remain unidentified. The bounded full-ligand circuit comparison therefore has
not run. [Measurement result and next inputs](identity_observation_assessment.md).
The sampling follow-up retains the pooled direction after every single-embryo
deletion, but corrected NANOG reverses in the weakest litter after one deletion.
Four-litter sign-reversal tails are 0.0625 one-sided; the much smaller embryo-label
tails require within-litter exchangeability. This is exploratory sampling
evidence, not imaging-noise calibration. Close further analyses of these four
litters pending new justified inputs. [Sampling result](identity_sampling_assessment.md).

Autonomous biological identity, general multigeneration inheritance in developing tissue, a chemically selected
persistent tissue axis and a successful mechanistic experimental prediction
excluded from fitting remain unestablished. Production developmental mechanics
and geometric transport closure have not been replaced by the restricted
explicit-interface prototypes.

The early Saiz litters and NG-2/4/5/7 are adaptively reused development data;
late Saiz and reserved reporter outcomes remain closed. Live ICM-specific
forecasting needs verified forecast-time membership, not terminal labels.
Physical loading prediction needs sample-linked pressure brackets, measured
pipette radii and a sample crosswalk. Existing local request drafts are not
additional evidence.

Use **one question, one bounded analysis, one report**. Preserve failed gates,
report histories as the replication units, and require a discriminating
observable and observation map before new fitting or mechanistic expansion.
