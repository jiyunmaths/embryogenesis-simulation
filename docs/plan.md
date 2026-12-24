# Research priorities

Determine which aspects of chemical differentiation, shape organization and
inheritance follow from an activator–inhibitor system coupled to deformable
cells. Treat these as separate outcomes. Chemical bistability in a small tissue
is an established model behavior, not the project's final objective.

Historical implementation/status narration is frozen in the
[lab notebook archive](lab_notebook/2026-10-26-historical-implementation-plan.md).
Run dates and progress belong in the [notebook](lab_notebook.md); this plan
contains decisions and next experiments.

## Current biological target — the mouse blastocyst

Focus the next tests on how a sealed mouse embryo forms and positions its fluid-filled cavity. Begin with public movie measurements and a CPU test of water and solute exchange between two pockets. Move to deformable contacts, a 64-cell tissue, a held-out experimental perturbation and finally fresh zygotes with matched hydraulic and identity controls. [Staged experiments and decision criteria](blastocyst_test_plan.md)

## Current cell identity priority — one early cue in a developing embryo

Start from a single zygote. Give it one small asymmetry, then let the fixed regulatory equations, ligand exchange and successive divisions determine whether persistent N-high and G-high profiles emerge. Measure when the profiles separate and whether reversing the cue reverses the bias among descendants. A split in total cell counts alone cannot establish control of the lineage map. [Entry-cue draft](entry_cue_protocol_DRAFT.md)

1. In the existing three developmental histories, compare zero cue with equal and opposite conservative N transfers at first cleavage. Follow the same lineage addresses at 2, 4, 8, 16 and 32 cells and after cleavage stops. Record both the continuous N/G contrast and the number of descendants that change profile. Check each history at both geometry timesteps. These comparisons test whether the cue can steer development on a geometry that already produces asymmetry. [No-cue developmental results](fresh_regulatory_history1203_assessment.md) · [Existing tiny-cue control](fresh_regulatory_tiny_input_assessment.md)
2. Test whether a localized fluctuation at the zygote stage is sufficient. Represent its direction before division and derive what each daughter inherits from the cleavage geometry. Compare zero cue, reversed cue and rotations relative to the numerical grid, with matched division schedules and no later random inputs. Verify how equivalent lineages behave under the zero-cue control. If the perturbed lineages diverge, measure amplification, persistence and retention after a subsequent division. Sperm entry motivates the timing and locality of the perturbation. The N/G circuit supplies the candidate gene regulation.

The [volume and spatial-cue interventions](entry_cue_origin_protocol.md) test the origin of the zero-cue difference and the first-daughter inheritance rule. The identity challenge follows the same established cells through an opposing pulse, withdrawal and another division. Score the original cells and both daughters by lineage address. [Formation results](entry_cue_origin_assessment.md) · [Registered persistence test](zygote_profile_persistence_protocol.md) · [Daughter recovery results](zygote_profile_persistence_assessment.md)

Within the zygote experiment, test how much of the initial spatial difference survives to cleavage when N mixes between neighboring material slices. Compare the measured daughter imbalance and the 32 descendant addresses at last cleavage and t = 24. [Mixing experiment](zygote_cue_mixing_protocol.md) · [Measured inheritance and lineage reversals](zygote_cue_mixing_assessment.md)

## Experimental benchmarks for the identity model

Use the [stage-response benchmark](../benchmarks/stage_response/README.md) to
predict mouse ICM marker composition after late MEK inhibition. Source data and
the split are prepared: 26 early endpoint embryos in four litters plus nine
starting littermates for calibration; 21 late endpoint embryos in five litters
reserved for evaluation. Shared collection dates are excluded from calibration.
This is a retrospective small-cohort test; published qualitative outcomes are
already known. Actual exposure duration must be modeled and a duration-only
baseline reported because stage and exposure length covary.

The [first conditional early calibration](../benchmarks/stage_response/CALIBRATION_RESULTS.md)
is complete and rejected. Full-fit endpoint/effect errors reach 14.65/16.36
percentage points; conditional omitted-litter errors reach 23.25/34.18 points.
Two log-trajectory references fail, but all independent endpoint-fraction
calculations preserve the rejection. Late outcomes remain closed.

The [bounded observation bridge](../benchmarks/stage_response/OBSERVATION_BRIDGE_RESULTS.md)
now passes the early starting-sample measurement gates: maximum omitted-litter
EPI-fraction error 1.92 percentage points and balanced classification accuracy
99.72%. All nine mapping widths preserve labels within the model's invariant
box; concentrations nevertheless differ substantially. This corrects the old
unbounded conversion and soft-readout ceiling, without identifying absolute
concentrations or proving developmental reachability. The cultured endpoint
measurement mapping is not validated by starting-sample label reconstruction.

The [bounded early response calibration](../benchmarks/stage_response/BOUNDED_RESPONSE_RESULTS.md)
is complete. Its 45 mapping-family grids and selected independent solver checks
pass numerically, but the predictive criteria fail: omitted-litter effect MAE
26.31 points versus 13.78 for the duration-only baseline. A 10% rise in the
endpoint N cut changes one fitted fraction by 54.38 points because many modeled
cells lie just above that boundary. No saved full-data grid candidate satisfies
all arm/effect limits, but off-grid possibilities remain untested.

The [cultured endpoint observation test](../benchmarks/stage_response/ENDPOINT_OBSERVATION_RESULTS.md)
now passes binary measurement criteria with control-only training. Rectangular
held-litter balanced accuracy is 98.81% in controls and 96.59% in treated embryos;
maximum litter arm/effect error is 4.30 points. The joint-marker comparator also
passes. Absolute model cuts remain unidentified: 81 combinations of cuts/widths
can be re-anchored to give identical marker labels. Close this classification
audit. It does not repair the failed response fit or establish functional fate.

The [frozen joint-marker test](../benchmarks/stage_response/JOINT_MARKER_RESULTS.md)
is complete: all seven evaluable litter/arm comparisons exceed the 0.20-rho
budget. The model gives rho=-1; qualified experimental litter means range from
-0.393 to -0.683. The eighth comparison is inconclusive because two modeled
profiles are sensitive to near-tie collapsing, despite identical raw ranks
across solvers. Preserve the registered global inconclusive status, the seven
qualified discrepancies and the uncalibrated measurement-noise limitation.
The shared-ligand steady relation G=rF/(1+N^2) explains why inverse ordering
can be rigid; it does not prove that all transient regimes fail.

The [bounded transient feasibility test](../benchmarks/stage_response/TRANSIENT_FEASIBILITY_RESULTS.md)
is complete. No full-data candidate among 119,070 satisfies the fraction or
rank constraints, and none of four omitted-litter predictions passes their
intersection. All selected state/fraction/rank numerical checks pass. Earlier
clocks improve omitted effect MAE to 11.62 percentage points versus 13.78 for
the duration baseline, but average improvement is not individual-gate acceptance.
The rank observable is now a calibration constraint, not unfitted validation.
This closes the registered refined clock/reception grid, not all continuous
parameters or observation maps.

The [saved-data diagnostic](../benchmarks/stage_response/TRANSIENT_DIAGNOSTIC_RESULTS.md)
is complete. Two of four litters have no joint-feasible saved candidate even
with independent clocks, reception and widths, so a shared clock alone does
not explain the grid failure. The full-fit profiles remain transient: residual
G lag is 0.086–0.889 of within-embryo G range, and only 4/18 endpoints are nearly
perfectly inverse. One failing litter retains rank agreement throughout its
selected window while fractions fail. Do not explain every discrepancy as
already-equilibrated G or loss of rank diversity.

The [controlled G-response intervention](../benchmarks/stage_response/G_RESPONSE_INTERVENTION_RESULTS.md)
is complete and numerically qualified. Raising tau_G from 0.1 to 1 at frozen
full-fit settings improves correlation agreement in seven of eight litter/arm
pairs, but worsens all eight fraction errors and all four treatment-effect
errors. Mean arm-fraction error rises from 6.36 to 43.57 percentage points;
the joint discrepancy rises from 1.7845 to 8.1161. This is a full-fit paired
sensitivity result, not omitted-litter performance. Slower G alone does not
repair the joint mismatch at these settings.

The [independent-constraint audit](../benchmarks/stage_response/CONSTRAINT_AUDIT_RESULTS.md)
is complete. The source assumes fast G/F but does not publish our numerical
tau_G=tau_F=0.1 values. Existing prepared measurements do not identify absolute
concentrations or technical noise. Depth correction changes rho by more than
0.05 in 24/26 endpoint embryos; this is processing sensitivity, not evidence
that correction is wrong. Keep corrected targets and the failed fits intact.

The [isolated Python reader test](../benchmarks/stage_response/LIVE_REPORTER_PYTHON_READER_RESULTS.md)
resolves processed-data extraction for nine untreated files (seven identifiers).
All nine lineage graphs pass structural checks, exact export round-trips and a
separate saved-array path audit. Raw N/G availability masks recover 30/60-minute
spacing, with 16 scheduled missing rows in NG-4 and one in NG-7. Instrument logs
remain unverified. Shared raw data and edges agree exactly across short/long
versions, but full-record min–max normalization changes earlier GATA6 values by
up to 0.210. First-frame division flags also differ from the author's degree-three
shortcut. These are measurement/reconstruction findings, not biological validation.

The [raw-observation division benchmark](../benchmarks/stage_response/RAW_DIVISION_BENCHMARK_RESULTS.md)
is complete: 201/250 divisions qualify in NG-2/4/5/7, with numerical reconstruction
passing to 1.11e-16. NG-1 and NG-3 were reserved at that point, with prior schema
exposure disclosed. NG-1 was subsequently opened for the registered
[hour-16 reporter test](hour16_opposition_assessment.md). NG-3 remains reserved.
NG-6 stays quarantined because its extra Sox2 fields
remain unexplained despite the paper's dual-reporter cross annotation. Longest
versions are fixed, raw rows unique, and event baselines use only predivision
measurements. The author loader already manually corrects root divisions for
stage annotation; the separate trace helper uses the degree-three shortcut.

The [development-only forecast comparison](../benchmarks/stage_response/DIVISION_FORECAST_BASELINES_RESULTS.md)
is complete: constant continuation beats linear extrapolation for both primary
channels in every embryo, with joint error 7.29% versus 18.26% of mother baseline.
All 201 divisions and both observation windows remain unchanged. Separate
least-squares reconstruction passes the fixed numerical gates.

The [matched nondividing control](../benchmarks/stage_response/NONDIVIDING_FORECAST_CONTROL_RESULTS.md)
is complete: 196/201 targets have controls at the same embryo/time and native
sampling schedules. Joint constant/linear losses are 7.31%/18.33% across division
and 4.92%/6.71% in controls. Excess linear penalty is +9.24 percentage points,
positive in all four embryos for both N/G channels. All 4,655 control pairs pass
the independent matching/numerical audit; reused windows remain identified.
This is an association with division, not evidence distinguishing regulation
from optics, nuclear segmentation or other cell-cycle effects.

The [shared reporter/hour adjustment test](../benchmarks/stage_response/DIVISION_ADJUSTMENT_LOEO_RESULTS.md)
is complete. Its numerical audit passes, but its development acceptance gate
fails: LOEO joint error changes only from 7.293% to 7.254%, with degradation in
NG-2 and NG-7 and higher NANOG error overall. All 201 divisions were retained;
each fold trained only on the other three embryos. Keep constant continuation
as the reference and retain this negative result. The previous control finding
does not establish a transferable shared offset or a biological reset.

The [state-to-fluorescence contract](../benchmarks/stage_response/LIVE_OBSERVATION_CONTRACT_RESULTS.md)
is implemented and verified on synthetic examples. Mean nuclear signal depends
on bright amount/volume, gain and background; division does not imply intensity
halving. Identical initial N/G fluorescence can have opposite G derivatives
under different hidden ligand states. This snapshot counterexample does not
prove that complete prehistory could never constrain model initialization.

The [synthetic prehistory identifiability test](../benchmarks/stage_response/SYNTHETIC_IDENTIFIABILITY_RESULTS.md)
is complete and independently verified. Unknown per-trace optics admit >1%
future disagreements in 4/8 near-exact native contexts and 7/8 contexts under an
illustrative one-percent observation budget. With two hourly observations,
near-exact forecasts differ by 25.94–34.68% of baseline. Known-optics searches
find agreeing forecasts, but do not establish uniqueness or exhaust the larger
observation-error tube. Clock uncertainty at equilibrium leaves the forecast
constant. Keep parameter and forecast identifiability distinct.

The [shared-calibration follow-up](../benchmarks/stage_response/SHARED_OPTICS_IDENTIFIABILITY_RESULTS.md)
is now complete and independently verified. Adding four diverse synthetic
trajectories narrows the first four cells' found near-exact forecast envelope
from 14.99% to 0.01056% in the sparse schedule; identical copies retain local
rank deficits. All eight shared conditions still admit >1% forecast separation
under the illustrative one-percent prehistory budget. These are bounded-search
results, not confidence intervals or experimental predictive acceptance.

Close this synthetic initialization panel. Shared embryo/reporter calibration
is an explicit candidate assumption, and compatible initial-state/clock
ensembles should be retained. Empirical forecasting awaits the eligibility and
calibration/error inputs below. The [mechanics/contact scorecard](mechanics_contact_scorecard.md)
is complete: saved-fixture reanalysis quantifies contact exchange errors and
derives practical consequence bounds from the unchanged area/gap gates.
None of the three estimators qualifies; independent Radau verification passes.
The [conditional contact reconstruction benchmark](contact_reconstruction_assessment.md)
is also complete: all 128 exact-profile fixtures resolve correctly, all sixteen
deformed controls are explicitly unresolved, and independent saved-result
verification passes. This is inversion under a known noiseless cylinder-profile
assumption, not a general moving-field contact method. The subsequent
[curved-interface reference](contact_geometry_assessment.md) passes 180 supplied
geometry cases, fifteen unknown-topology controls and independent area/transport
audits. It qualifies bookkeeping under asserted topology, not field-to-topology
discovery. The [minimal mechanical event panel](contact_dynamics_assessment.md)
now also passes: 21 dry-contact paths, three uncertainty controls, independent
amount-based Radau verification and 62 tests. It qualifies force/state-driven
timing and exchange under an imposed linear-compliance/area law. Close the
area-only and numerical event panels. Next establish a physically calibrated
contact/medium closure and a loading/unloading prediction excluded from fitting;
do not expand the inverse fit, force sweep or timestep panel. The dry proxy's
zero-load area tends to zero and cannot supply adhesive/cortical compaction.
The [physical-input and rupture assessment](contact_physics_assessment.md) now
reproduces the human static target and compares geometry-to-force relations on
88 raw mouse doublet endpoints. Close this retrospective diagnostic. Before
fitting a dynamic contact law, obtain the missing pipette/pressure brackets and
resolve sample grouping (fourteen source-ID tags versus thirteen reported
experiments), then reserve a distinct loading/separation protocol. The
[minimum input contract](contact_physics.md#minimum-input-contract) defines those
inputs. Static interfacial balance and rupture force are separate targets;
neither qualifies film drainage or the moving-field contact interpretation.
The bounded public recovery check is now complete: all 88 movie objects are
checked, four are empty, and first-page text from the other 84 provides no
pressure record. Only 53 table IDs have conservative filename matches; parent
embryos remain unknown. One caption supplies an unmapped WT pressure bracket,
but not its pipette radius. Use the prepared
[measurement request](contact_physics_data_request.md); do not repeat the
inventory/header audit or fit a dynamic law without new inputs. No independent
loading-protocol evaluation is currently established.

The [preforecast ICM source audit](../benchmarks/stage_response/PREFORECAST_ICM_ELIGIBILITY_RESULTS.md)
is complete: membership is not established for the 201 candidate events. The
main trace flag uses terminal membership; extra annotation files do not have
verified applicability to this cohort and time. Zero qualified annotations means
unknown coverage, not zero ICM cells. Do not repeat this audit without new inputs.

Next obtain verified forecast-frame compartment annotations or suitable images
and their node mapping, following the prepared
[data specification](../benchmarks/stage_response/PREFORECAST_ICM_ANNOTATION_REQUEST.md).
A [public availability search](../benchmarks/stage_response/ICM_PUBLIC_DATA_SEARCH.md)
found no verified matching stacks or current-frame labels. The repository's live
main remains at the audited revision. A local
[email draft](../benchmarks/stage_response/ICM_DATA_REQUEST_EMAIL.txt) and verified
201-mother request packet are prepared on data4; no request has been sent.
This cohort's mechanistic comparison awaits new annotation/image input. Keep the
all-cell benchmark empirical until this input is resolved, or explicitly select
another suitable dataset. No terminal-label selection or unvalidated centroid
rule. With a qualified cohort, register prehistory-only initialization, observation scale/background,
reporter approximation, full ligand dynamics, reception and physical clock.
Recompute the unchanged constant rule on any newly registered event cohort.
Do not alter kinetics on the assumption that division effects are calibrated.
The division benchmark has not been scored on NG-1 or NG-3. NG-1 reporter
outcomes have been inspected for the [hour-16 test](hour16_opposition_assessment.md).
The full source inventory
has 17 MAT files for 15 filename identifiers; only the nine NG files were opened.
Do not treat interpolated samples as independent observations or use final fate
labels as initial predictors. Preserve the registered embryo-level split
before kinetic fitting or treated-outcome analysis; flag missing litter
metadata and differing reporter/drug preparations. No tau sweep, compensating
clock refit or GPU histories follow from the negative intervention. Keep the
original late evaluation set closed.
Neither fitted clock nor drug coefficient is a measured biological estimate.
Late outcomes stay closed; a conditional fit also cannot supply the stage-only
starting-state prediction required for that benchmark. No automatic GPU histories
or expanded biological sweeps follow.

The existing model's complete-blockade limit was checked analytically and with
two CPU solvers: G decays and N approaches alpha regardless of starting profile.
This is not a calibrated prediction for a real dose or finite duration. Mechanics
remains a separate unresolved integration problem; its junction failures do not
block this ICM-only benchmark or justify another automatic correction sweep.

## Existing evidence and integration constraints

The [history 1203 feedback-withdrawal replication](division_feedback_history1203_assessment.md)
is complete and aggregate-qualified. It repeats the positive contribution
to division-associated family contact correlation in history 1202, while
formation and endpoint profile allocation survive withdrawal. Close this
bounded comparison; no replacement history or parameter sweep follows
automatically. Individual-cell trajectory exclusions and the absence of
sorting, a new axis or autonomous inheritance remain. Keep the
[short-path acceleration acceptance](development_speed_assessment.md)
separate from full-window scientific qualification. Larger algorithm changes, especially
local cell grids or a different time integrator, require their own controlled
comparison rather than extrapolation from kernel timing.

The [completed saved-endpoint decomposition](contact_organization_decomposition_assessment.md)
explains the feedback-by-division association primarily through normalized
contact weights on largely shared connections. Chemical-value terms are
below the declared floor. Close that CPU analysis; it does not establish
physical sorting or dynamical causation. The
[completed moving/dividing instructive challenge](moving_identity_cue_assessment.md)
supports aggregate plasticity and incomplete recovery in history 1203. Residual
intracellular differences survive the cue, and individual-cell categorical
qualification remains failed in the challenged arms. The next identity-focused
question is whether retained continuous N/G information or the network context
determines return after withdrawal. Mechanical calibration takes priority before
expanding shape claims or repeating expensive moving challenges.

The [completed contact-recovery assay](contact_recovery_assessment.md) passes
all fourteen numerical paths and ten paired comparisons after a separately
recorded radius-representation audit correction. The undisturbed preparations
meet common-state tolerances by t=21, but every perturbed path fails full
recovery and the stationary-bound-pair criterion remains unmet. Close this
bounded assay without automatically lengthening it. This motivated separate
control of free-surface and contact tensions, with compaction geometry and
intact cell interiors assessed before returning to developmental shape claims.
The original failed audit remains preserved.

The [completed independent surface/contact-tension screen](surface_contact_tension_assessment.md)
qualifies numerical agreement and compaction in an experimental three-phase
axisymmetric model with an explicit medium. At fixed contact tension, stronger
free-surface tension increases the measured cap-angle proxy while retaining
distinct interiors. The 2x and 4x branches pass common-state and stationarity
screens; the 1x baseline fails both. This is a candidate constitutive model,
not a change to the production GPU backend or experimental calibration.
The [completed full-3D comparison](surface_contact_3d_assessment.md) accepts all
eight paths, four timestep pairs and four axisymmetric-reference comparisons.
The 2x candidate compacts and passes stationarity and elliptic-return screens.
The 1x baseline also restores the distortion but remains nonstationary; return
is therefore not a unique consequence of the stronger surface tension.
The [completed Cartesian mesh refinement](surface_contact_mesh_assessment.md)
passes all four spacing-0.0105 paths, two timestep pairs and four comparisons
with the accepted spacing-0.014 paths. Stationarity and elliptic return persist;
the maximum late-window angle discrepancy is 0.033 degrees. Physical domain,
interface width and material parameters remain fixed. This is bounded two-mesh
agreement, not a formal convergence order, general stability or spontaneous
axis formation. The [completed combined calibration](doublet_calibration_assessment.md)
passes all four mechanical paths at the embryo-weighted human tension-ratio
target (gain 2.213187). Contact measurements on 132 saved fields pass mesh,
timestep, azimuth and conservative-exchange checks, but known-area/positive-gap
accuracy fails: no tested estimator satisfies every sharp-contact gate.
The [pairwise material and explicit-contact reference](interface_contact_reference_assessment.md)
now passes its bounded CPU screen: twelve planar energies, eight relaxation
paths, four timestep pairs, four sharp-junction references and 32 supplied-face
contact fixtures. The original zero-flux reporting failure is preserved; an
additive audit checks actual-versus-initial identity without changing tolerances.
The [completed moving asymmetric diffuse-junction test](moving_junction_assessment.md)
passes all eight numerical paths and eight refinement comparisons, but fails
physical qualification: all paths miss the angle/radial-readout gates, and
seeded fourth-phase peaks grow about 7.7-fold. The completed
[saved-field diagnostics](junction_diagnostics_assessment.md) find energy-lowering
fourth-phase insertions in all 24 probes. Independent tangent fits reduce the
angle error to 0.47–0.52 degrees in the range resolved for all states, implicating
the original measurement center, but leave the energetic failure intact.
The [four-phase barrier screen](junction_barrier_assessment.md) preserves all
binary fixtures and passes the broad probes at lambda >=1 in the tested panel,
but every coefficient leaves negative local energy directions. No coefficient
is eligible for moving registration under that quartic model. The subsequent
[ternary-overlap screen](junction_ternary_assessment.md) selects alpha=1: all 24
broad probes, twelve local energy/growth checks, four removals and binary/planar
controls pass. An additive high-precision audit resolves misleading finite-step
derivative signs at the twelve weakest points. This term preserves binary profile
tensions but changes active ternary motion substantially. The
[completed moving qualification](moving_ternary_stable_assessment.md) fails:
all eight individual numerical paths, four mesh comparisons, tangent/position
checks and initial-seed decay pass, but both fine-grid timestep pairs, all
stationarity gates and fine-grid local suppression fail. High precision confirms
negative insertion slopes on the evolved fine-grid interfaces at both clocks.
The original failed arithmetic preflight remains preserved; the stable evaluation
passes reference agreement and 70 tests but does not remove the physical weakness.
The [completed local challenge](junction_local_challenge_assessment.md) confirms
2.66–2.69-fold extra-phase amplification in both fine-grid saved states over 0.1
model time. All 18 paths and nine continuation-clock pairs pass; fine-grid
amplitude agreement also passes. The coarse control decays but fails amplitude
independence (30% versus 5%), so the full panel is not accepted. Energy decomposition
identifies the gradient-flux contribution as the dominant negative slope.
The [completed fixed-profile refinement](junction_profile_refinement_assessment.md)
passes all 24 frozen cases and six profile/radius comparisons: smooth directions
have positive energy slopes, agree with continuous variation within 0.056%, and
have negative weighted initial growth. A separately labeled matched diagnostic
finds that either widening the insertion on the original field or smoothing the
field at the original voxel changes the sign. This localizes the original
weakness; it does not invalidate it or establish moving spatial convergence.
The [completed defect-recovery test](junction_defect_recovery_assessment.md)
passes all 24 paths, 12 clock pairs and eight amplitude comparisons. No selected
site or inner-region weakness returns during the 0.1 continuation after smoothing;
inserted seeds lose about 98.98%, while original controls amplify 2.66–2.69-fold.
Seven susceptible sites remain outside the treated region at the endpoint.
All 129 pins verify, saved-field readouts reproduce and 87 tests pass. This closes
the bounded local-recurrence question, without repairing the parent trajectory's
failed clock check, nonstationarity or global stability.
Do not automatically extend this diagnostic sequence or launch another correction
sweep. The [completed calibration scorecard](mechanics_contact_scorecard.md)
retains the accepted symmetric-doublet realization but blocks developmental
promotion on contact accuracy and moving-material qualification. At a known
touching fixture the overlap estimate shortens exchange half-time by 25.08%;
at a one-width sharp gap it gives 45.04% false contrast loss over the touching
reference half-time. The [completed profile inversion](contact_reconstruction_assessment.md)
passes the known-profile panel and rejects curved controls; general curved or
moving contacts remain unqualified. The [curved mesh reference](contact_geometry_assessment.md)
now qualifies area/exchange given explicit topology; generating and maintaining
that topology from mechanics remains open. Preserve explicit unresolved outcomes and
the original gates; all-unresolved output cannot qualify the mapping. Production
mechanics is unchanged; no developmental
integration is qualified by the local smoothing intervention.
Pause asymmetric volume-constrained doublets and packing until the revised
junction passes qualification.
The earlier near-planar screen does not qualify moving junctions. Explicit supplied
faces do not solve contact reconstruction from evolving diffuse fields; that
mapping and unresolved-gap handling remain separate blockers.
Do not substitute another symmetric-doublet sweep for resolving these blockers.
Physical length, time and permeability remain uncalibrated; do not promote this
doublet-only comparison into the developmental solver.
Do not automatically lengthen the baseline or promote
the surrogate into developmental runs. Contact transport must be recalibrated
if this different interface representation is eventually adopted.

## Ordered tests

1. **Kinetics robustness: the first decision is resolved.** The
   [accepted CPU screen](kinetics_robustness_assessment.md) finds finite low-branch
   folds with positive basal production. Stronger-coupling coexistence survives
   over part of the tested range; arbitrary weak-supply retention is specific to
   the zero-basal model. Saturation also changes which contexts are bistable.
   Do not expand another target-only memory grid; the full network is now checked.
2. **Theory and existing-data predictors: bounded analyses complete.** The [full-network continuation
   study](network_continuation_assessment.md) resolves two bounded slices:
   positive basal production and global withdrawal at rho=0.001. It finds finite
   tracked-branch folds, plus confirmed alternative patterns after some branch
   losses. The [finite-network argument](network_weak_coupling.md) resolves the
   limiting positive steady-state question. Do not expand the memory grid or
   claim that all attractors/basins have been mapped.

   The [early-predictor analysis](cell_role_predictors_assessment.md) uses t=18
   attributes and leaves entire histories out. A scaled initial-chemistry/contact-
   graph forecast predicts later relative roles; individual geometric/polarity
   attributes have near-zero held-out amplitude R². No attribute consistently
   improves the initial-chemistry regression in all three histories. Sisters
   tend to develop opposite roles, but compensating division noise and shared
   context are confounded. These are exploratory associations, not causal
   selection or a biological identity rule. Do not expand the predictor grid.
3. **Transport sensitivity: the bounded comparison is complete.** The [accepted frozen screen](contact_law_comparison_assessment.md)
   compares area/distance exchange with membrane-limited g=P A using one fixed
   initial trace calibration. Early formation and mature inherited retention
   survive in all three histories. Mature initiation increases from 2/12 to
   7/12 nested contexts; history 1103 polarity/full regain growing modes. The
   all-history loss of those modes is therefore specific to the current law.

   The [accepted moving comparison](moving_contact_law_assessment.md) tests
   history 1103 polarity with both laws and matched near-uniform/inherited
   starts for 240 elapsed units. All eight paths and four same-start timestep
   pairs pass. Both laws retain inherited patterns and both moving probes fail
   to form. Membrane transport loses its last growing mode at elapsed 40.5,
   before frozen onset at 137.5. The initiation/maintenance distinction survives
   this constitutive change in one selected history; passive, polarity and
   dilution effects remain confounded. Axis ratios decrease by only about 1%.
   The calibration and separate polarity graph are fixed; no default changes.
   Full development under membrane exchange and general area accuracy remain
   untested. Carry this limitation into later cohort work; do not expand this
   mature-state persistence comparison before addressing shape and inheritance.
4. **Moving mechanics: the selected candidate gives a bounded negative outcome.**
   The [completed moving comparison](moving_mechanics_assessment.md) accepts
   all 24 paths and twelve full-window timestep pairs in three mature histories.
   The candidate c_gamma=0, c_A=0.9, chi=0.35 and its adhesion/polarity controls
   change contact weights while retaining chemical heterogeneity. None passes
   the sorting or additional-shape screen over sixty units. The one lost
   contact in history 1103 combined is timestep-reproducible, with no gained
   contact. The favorable [local response](mechanics_shape_screen_assessment.md)
   therefore did not establish finite-window sorting or a new tissue axis.
   Record this tested parameter point; do not automatically extend the horizon
   or sweep stronger couplings. Other parameters and intervention during
   development remain open. The general-adhesion GPU adapter has scoped mature
   acceptance and rejects division. No qualified cheap mechanics surrogate
   currently exists; one is still needed before a large sweep or cohort.
5. **Inheritance through 16 -> 32 -> 64 cells.** The registered
   [16-to-32 pilot](inheritance_pilot_assessment.md) finds persistent contrast
   with partial, threshold-dependent maternal-role retention in one existing
   feedback-off history. Its controls include
   no-division, zero-partition-noise and standard-partition-noise controls,
   paired timesteps and frozen post-cleavage geometry. Generality across histories,
   kinetics and ongoing division during formation remains open; this result
   does not establish autonomous identity. Execution status belongs
   in the [lab notebook](lab_notebook.md). The separate
   [regulatory post-pattern pilot](post_pattern_division_assessment.md) now
   qualifies retention in all four daughters of two selected families from
   history 1203 through one actual division, with no-division controls and
   delayed readouts. This supplies no new independent history and does not
   test formation during ongoing proliferation. For later cohorts, track
   daughters relative to their mothers, unrelated matched cells and
   changing neighborhood. Distinguish passive chemical partition at birth from
   recovery and persistence after a declared post-division interval. Retain the
   full 120-cubed fields for this bounded pilot; local per-cell fields or a
   cheaper mechanics representation still require qualification before scaling
   beyond the current full-field capacity or toward a larger cohort. In the
   older GM experiments, compensating daughter noise favors sister differences
   before patterning; separate partition-noise effects from neighborhood effects and
   inherited patterned states with matched controls.
   The [whole-generation formation pilot](whole_generation_formation.md)
   now targets continued cleavage across the whole tissue: one staggered
   division for every starting cell in history 1203, from 32 toward 64, with
   no-division controls and both clocks. It retains zero partition noise and
   the existing equations, and measures maternal eligibility before each
   birth plus delayed daughter outcomes. This is one supplied asynchronous
   wave, not unrestricted proliferation or multigeneration inheritance.
   The [completed memory recovery](whole_generation_memory_recovery_assessment.md)
   now passes the actual-state capacity checks and the full aggregate
   scientific comparison: all 32 starting mothers divide and profile formation
   overlaps active cleavage at every threshold and both clocks. Endpoints
   contain 32 N-high/32 G-high profiles, with unchanged observed onset versus
   no division. Primary delayed retention is 40/40 eligible daughters at
   both lags, but four transient label disagreements keep whole-tissue and
   all-daughter trajectory qualification failed; retain that limit instead of
   selecting successful families. The tissue becomes rounder and spatial
   correlation increases, without a causal sorting result or new axis.
   The [first allocation failure](whole_generation_formation_assessment.md)
   remains preserved. **Remaining scientific gaps: whole-wave replication
   across developmental histories and profile retention under instructive
   signaling/neighborhood changes.** Do not infer a population rate,
   autonomy or multigeneration inheritance, and do not automatically expand
   to 128 cells before those questions are addressed.
   The [completed daughter-context assay](daughter_context_assessment.md)
   qualifies all 64 daughter and 32 undivided targets after reciprocal N/G
   exchange: every transferred profile persists through twelve units in the
   finite evolving ligand network on frozen geometry. Both groups already
   support this persistence; division-created memory is not demonstrated.
   A post hoc local analysis places all checked inputs inside the N/G
   coexistence interval, explaining why these opposite-profile sites remain
   permissive. **Close the exchange assay. The next identity challenge should
   use a declared cue excursion outside that interval for a sufficient
   duration, rather than more exchanges within it.** Whole-wave replication
   and moving-neighborhood challenges remain open; the original trajectory
   exclusion stays failed and no further study is queued automatically.
   The [registered instructive-cue assay](sustained_cue.md) now tests that next
   question on the same complete 32/64-cell endpoint exports. A finite evolving
   reservoir supplies high or low ligand for twelve units, then disconnects for
   twelve units of recovery. Require actual inputs outside the local coexistence
   interval before interpreting resistance, switching or return. Native/sham,
   all cells, both source clocks and five solver/formulation variants are kept.
   The [completed cue assessment](sustained_cue_assessment.md) accepts all 80
   integrations and eight paired contexts: every target switches during its
   opposing cue. After withdrawal, all targets pass through intermediate
   expression and reorganization remains active at the endpoint. Opposite
   profiles satisfy the strict final-unit readout in 34/48 high-cue targets and
   2/48 low-cue targets, but none retains that category uninterrupted throughout
   recovery. These are finite-window response measurements, not stable-memory
   rates. Close this assay; distinguish ongoing repatterning from a settled
   attractor before adding another memory grid. This frozen-network intervention
   adds no developmental history or shape test; moving/dividing context challenges
   and whole-wave developmental replication remain open. No follow-up is queued.
   The [completed equilibrium diagnostic](cue_equilibria_assessment.md) now
   verifies the unstable intermediate state and predicts all 40 declared local
   passages with 1.00–1.52% error. Only the 32-cell high-cue arm has net growth
   over the full chosen one-unit window. Post-cue endpoints remain far from
   equilibrium; native controls are extremely close to stable roots but still
   fail the strict 1e-8 stationarity threshold. All 64 candidate roots pass
   residual checks; five of six root-selection comparisons qualify, while the
   64-cell high-cue search selects different saddles between clocks. Do not
   retune its seeds or interpret root finding as basin evidence. Close this
   frozen diagnostic and prioritize independent whole-wave development with
   ongoing division and matched controls. Eventual post-cue assignments remain
   unresolved, without extending another memory grid automatically.
   The [history-1202 whole-wave replication](whole_generation_history1202.md)
   now tests the same 32-to-64 schedule in a second independently generated
   existing history. Keep material feedback, both source clocks and all original
   gates; reuse its accepted no-division paths/references only after mandatory
   actual-entry equivalence checks. The source's failed cellwise gate stays
   explicit. This is an independent-background aggregate replication, not a new
   zygote, a population rate or a wave-stage polarity-necessity test. Matched
   feedback/polarity interventions during continued division remain open.
   The [completed replication](whole_generation_history1202_assessment.md)
   accepts formation/cleavage overlap at all thresholds and both clocks:
   64 endpoint cells, 30 N-high/34 G-high, with no resolved onset change versus
   no division. All endpoint daughter assignments match undivided maternal
   counterparts. Four transient categorical disagreements keep individual-cell
   and daughter trajectory gates failed; the 24/24 primary eligible daughters
   retained at both delayed readouts remain descriptive. Tissue axis ratio
   decreases 11.39%; contact correlation rises even in a post hoc comparison
   on the same 32 maternal families. Formation through a full wave is now
   supported in two independent existing histories. The
   [completed common-entry feedback withdrawal comparison](division_feedback_assessment.md)
   resolves a positive material-feedback contribution in history1202. The
   family-matched Moran interaction is+0.07922/+0.07934 at the two clocks,
   above the registered0.01 criterion. Division increases correlation with
   feedback ON and OFF, while primary formation times and all endpoint classes
   agree. Both wave arms become rounder; individual-cell trajectory gates remain
   failed. All integrations, reference/probe and aggregate clock gates pass;
   a separate reporting recovery preserves the original NumPy-Boolean write
   failure and production outputs. This supports a contribution to contact
   correlation, not physical sorting or a new axis. All arms retain the prior
   developmental feedback history, and polarity tension is zero. The
   [registered1203 replication](division_feedback_history1203.md) keeps the same
   four-arm interaction, physical model, schedule, clocks and0.01/fivefold
   uncertainty criterion. It reuses four accepted ON paths and adds four OFF
   paths/16 CPU references. Record the qualified no-division source and failed
   individual-trajectory wave separately. The serialization-only report fix is
   included before launch. Positive, reversed or unresolved effects are valid
   outcomes; no parameter adjustment or replacement history follows automatically.
   The [completed replication](division_feedback_history1203_assessment.md)
   resolves +0.05983/+0.06005 with the same 0.01 threshold. Both aggregate
   branch audits, all 16 new references and the independent factorial
   reconstruction pass. Primary onset and endpoint assignments agree ON/OFF;
   both wave arms become rounder. Three of four arms remain excluded from
   individual-cell trajectory claims. The two histories support a repeated
   contact-correlation contribution, not a population rate, sorting or a new
   axis. The launch recovery and user-interrupted execution remain preserved;
   the [explicit faster continuation](division_feedback_optimized_resume.md)
   completed without changing scientific equations or thresholds. No further
   run is queued automatically.
   Its [endpoint decomposition](contact_organization_decomposition_assessment.md)
   now resolves the contact-weight contribution in both backgrounds. Relative
   conductance changes on shared modeled edges dominate; chemical-value and
   gained/lost-edge interaction terms remain below the effect floor. Separate
   tension/adhesion mechanisms, physical sorting and individual inheritance
   remain open. This diagnostic adds no simulation or independent history.
6. **Population regulation and a biological identity comparator.** The
   [completed frozen composition assay](population_regulation_assessment.md)
   finds no compensation after the selected high/low cell removals in any of
   three mature histories, at either rho=0 or rho=0.01. Particular high-cell
   additions restore composition only in history 1101; chemical contrast
   persists throughout. Persistence therefore does not establish regulation
   of population composition. Keep the explicit graph-attachment convention
   and absence of progenitors visible. The first
   [intracellular regulatory comparator](regulatory_comparator_assessment.md)
   is now complete with partial scoped acceptance: global reception gives
   some early compensation in all three histories and none after maturation;
   contact reception gives uneven recovery, including mature switching.
   Opposing signal challenges reverse all N-high profiles. One source-clock
   comparison is excluded, one endpoint is scientifically unsettled, and no
   irreversible biological identity is established. The
   [finite extracellular comparison](extracellular_regulation_assessment.md)
   now retains some early compensation in all three histories with broader
   conservative transport, including slower response times. Mature recovery
   persists in selected cases in two histories; intermediate profiles and
   threshold sensitivity limit binary composition claims. Eleven of twelve
   weaker-transport preparations fail the stage/reference requirements rather
   than failing to form chemical differences. One trajectory comparison is
   excluded; no tolerance or horizon was changed. The completed
   [retained-space control](retained_space_assessment.md) now shows that the
   broader-transport mature recovery depends on deleting extracellular space
   along with cells. Retention removes that recovery; some early recovery
   persists, with timing/history dependence. Continuous profile measurements
   reveal responses hidden by unchanged counts. Residual ligand selects
   different locally stable endpoints in eight selected early contexts, nested
   in two histories. All new comparisons pass; the parent exclusion remains.
   The [completed mechanism controls](extracellular_mechanism_assessment.md)
   separate those effects in the mature fast-response setting: removing vacant
   decay restores four selective recoveries in history 1101; preserving indirect
   routes alone removes two in history 1103. History 1102 gains a categorical
   restoration where deletion already gave continuous but unresolved recovery.
   All 72 new pairs pass. Zero-decay full and reduced networks reach identical
   occupied-cell endpoints in all 36 contexts, despite different transients.
   The [split-clearance extension](extracellular_clearance.md) now separates
   bulk degradation from per-cell uptake. It proves that intact frozen dynamics
   cannot identify the split under the matched reference parameterization.
   All 108 [intermediate-mixture comparisons](clearance_split_assessment.md)
   pass: only two categorical restorations and three continuous improvements
   remain across the new nested cases. No physiological fraction is fitted.
   The [amount kernel qualification](extracellular_amount_assessment.md) now
   passes frozen recovery, closed exchange, conservative remapping/division,
   cell-associated secretion/uptake inheritance and second-order coupling under
   prescribed geometry. These are numerical reference problems, not validation
   of extracellular geometry or new developmental evidence.
   The [bounded recorded-geometry replay](extracellular_geometry_replay_assessment.md)
   now preserves those budgets through history 1101's 16-to-32 schedule, and
   its division-only controls reproduce frozen chemistry. It remains failed
   as a whole: both patterned-start midpoint paths miss the finest timestep
   target, and both starting states are sensitive to 0.3-versus-0.6 snapshot
   spacing. Original mechanics-clock agreement does not resolve this.
   The [completed event-resolved refinement](extracellular_geometry_refinement_assessment.md)
   now passes its registered screens: both GPU paths reproduce exactly,
   0.075/0.15 sampling comparisons pass with measured event graphs retained,
   and the finest 0.0046875 chemistry-geometry step passes. The independent
   concentration and budget audit also passes. All 32 patterned-start daughters
   retain their initial maternal profile class over twelve units; near-uniform
   starts develop contrasting profiles. This remains one reused history with
   prescribed geometry, not a regulatory developmental trajectory from a zygote.
   The original failed study remains failed, and the coarser 0.15/0.3 sampling
   differences still exceed 0.01. The [registered online integration test](online_regulation.md)
   has [completed with a reference-consistency failure](online_regulation_review.md).
   Both patterned starts pass; both near-uniform starts exceed the independent
   Radau–BDF limit despite passing online timestep and conservation checks.
   Exact source mechanics reproduction passes. The separate
   [native-boundary reference check](online_reference_check_review.md) also
   remains failed: both near-uniform original-tolerance BDF comparisons and
   their tolerance refinements exceed 1e-5. Tighter solver pairs pass, and
   Radau changes by less than 7e-10. The subsequent
   [independent amount reference](online_amount_reference_review.md) passes all
   eight cases, both solvers, both tolerances and the separate concentration
   comparisons. This accepts the bounded online division window under the new
   reference method; prior failed audits stay failed. A division-map execution
   recovery preserves the original attempt and requires exact map matching.
   The [completed regulatory-mechanics comparison](regulatory_mechanics_review.md)
   accepts all twelve paths and six timestep pairs in this same division window.
   Continuous N-dependent tension/adhesion changes contact organization, including
   after sister contacts are excluded, but leaves endpoint profile assignments
   unchanged. Near-uniform starts yield 16/16 profiles; patterned starts retain
   all 32 maternal profiles. Family Moran I remains negative and all branches
   become less elongated. Polarity reduces endpoint conductance by about 7%
   without preventing formation. This is one reused history and a declared
   material law, not biological identity or established tissue sorting.
   The [regulatory checkpoint qualification](regulatory_checkpoint_assessment.md)
   passes all four exact replays, twenty-four restores and twenty sixteen-step
   resumed/uninterrupted comparisons. The registered
   [post-division response/common-context comparison](daughter_response.md)
   has [completed with bounded numerical acceptance](daughter_response_final_review.md).
   No daughter state-transfer, mother state-transfer or native mother–daughter
   response comparison exceeds the registered 0.01 floor. Transferred daughter
   profiles persist; a transferred high-N state in the selected G-high mother
   relaxes to an intermediate/threshold-sensitive profile. This supports
   developmental-context dependence but does not isolate division or establish
   autonomous identity. Close the bounded pulse assay. The
   [common-ligand-input control](common_ligand_assessment.md) is now complete:
   contrasting initial N/G states remain separated under identical imposed
   signals; changing mother/daughter signal histories with initial state fixed
   reproduces the selected recipient's primary classification difference.
   The signal effect depends on recipient context. These are finite-window,
   externally supported differences in the same reused history; no proof of
   stable attractors or ligand-free autonomy. Close this bounded control without
   expanding the pulse grid or another long memory characterization. Its
   original dense-budget exactness failure remains recorded alongside a
   separately accepted interpolation-batching recovery. The original
   daughter-response worker-dispatch failure also remains preserved
   alongside its accepted recovery. One reused history; fixed maternal families
   30 and 23, daughter side zero, selected before responses. Separate copied birth
   concentrations from retained behavior. Do not
   automatically lengthen the horizon or sweep stronger couplings. Fresh-zygote
   regulatory development during resolved-profile formation remains open. The
   [fresh regulatory development pilot](fresh_regulatory_development.md) starts
   this step with history 1201, feedback off, one to thirty-two cells and a fixed
   t=0–24 window. The [completed reference confirmation](fresh_regulatory_reference_confirmation_assessment.md)
   now grants scoped aggregate acceptance after its independent audit: all 28
   refined-geometry comparisons pass, maximum 4.182e-6 against 1e-5, alongside
   the full passing fine-geometry ladder and original aggregate mechanics checks.
   The [original pilot failure](fresh_regulatory_pilot_assessment.md) and
   [earlier reference-ladder failure](fresh_regulatory_reference_recovery_assessment.md)
   remain preserved. No further reference tolerance escalation is needed for
   this bounded scope. The [completed tiny-input sensitivity control](fresh_regulatory_tiny_input_assessment.md)
   resolves changes in continuous chemical contrast/distributions from one
   relative 1e-6 N redistribution at the first division. All 24 reference
   comparisons and eight aggregate geometry-clock checks pass. Endpoint 16:16
   profiles and lineage assignments remain unchanged, while no onset shift
   meets the registered 0.30 floor. Transient cell-specific changes differ
   between geometry clocks and remain descriptive. Close this bounded assay
   without expanding the input grid or accuracy ladder.
   The [completed matched mechanics comparison](fresh_regulatory_mechanics_assessment.md)
   accepts all three feedback branches in history 1201. All preserve primary
   onset and endpoint 16:16 profiles; polarity reduces conductance by about
   9.5% and combined feedback by about 8.5%, without suppressing formation.
   Shape changes remain small and correlation excluding sister contacts remains
   negative. This is one history, not general polarity independence or sorting.
   The [second reserved history](fresh_regulatory_history1202_assessment.md)
   now passes all eight trajectories, 32 references and four audits. All
   conditions finish with the same 15:17 assignments and primary onset;
   polarity reduces conductance by 9.15% and combined feedback by 8.47%.
   The [completed third history](fresh_regulatory_history1203_assessment.md)
   closes the original cohort: every condition forms profiles in all three
   histories despite polarity-associated contact remodeling. Broad sorting
   and an additional axis are not demonstrated. The resolved profiles in
   all three histories appear after the last division;
   every dividing mother remains intermediate, so inheritance has no eligible
   observations. Cellwise trajectory agreement qualifies only for history
   1203 material feedback. The [completed two-family post-pattern division
   pilot](post_pattern_division_assessment.md) qualifies conditional retention
   in four daughters, with matching no-division controls and both delayed
   readouts. This separate 32-to-34 intervention supplies no additional
   developmental replicate. The [completed sparse-division formation
   pilot](formation_division_assessment.md) adds a bounded positive overlap
   result in the same history. From the unresolved t=16.2 entry, primary
   coexistence starts at 17.55 and meets the persistence criterion at 18.60,
   during two staggered cytokineses, with an actual birth in between. The
   no-division control forms at the same observed times. The stricter threshold
   confirms persistence after division ends, so full overlap is not
   threshold-independent. All four daughters resolve to G-high from mothers
   still intermediate at the primary threshold; this is profile resolution,
   with zero eligible primary-threshold retention observations. Aggregate and
   selected-daughter numerical gates pass, but one unselected cell's transient
   label disagreement leaves the whole-branch categorical trajectory gate
   failed. This 32-to-34 intervention is not a new independent history,
   unrestricted proliferation or a 32-to-64 cohort. The next developmental
   gaps are broader replication and formation under sustained
   proliferation, followed by multigeneration and context tests; another
   mature-state persistence window would not address these gaps.
   The [completed history-1202 replication](formation_division_history1202_assessment.md)
   passes primary overlap in a second existing developmental background, using
   the same onset-relative due-time offsets. Onset/confirmation are 18.30/19.35,
   unchanged from no division, with an actual birth in between. Two daughters
   resolve to N-high and two to G-high; both mothers remain intermediate at
   the primary threshold before birth, so there are again zero eligible
   primary inheritance observations. Selected-daughter trajectories qualify
   (log error 0.001165), while whole-tissue individual-cell qualification stays
   failed (0.012580 and two transient label disagreements). The stricter
   threshold misses full overlap. These two timing-aligned histories support
   the bounded result; another two-mother repeat would not test sustained
   proliferation. The [whole-generation follow-up](whole_generation_memory_recovery_assessment.md)
   now demonstrates formation through one complete 32-to-64 wave in history
   1203 at both clocks and all thresholds. Its all-daughter trajectory gate
   remains failed, and it adds no new zygote history. Broader whole-wave
   replication and retention under instructive context changes remain open before claiming
   generality or autonomous multigeneration inheritance.
   Do not silently extend the original capped pilot
   or infer population-level robustness from this small cohort.
   Keep clearance uncertainty and continuous measurements explicit; numerical
   refinement alone cannot validate physical extracellular routes.
   These mature results do not qualify early or slower-response interventions;
   do not expand another long memory grid.
7. **A larger cohort.** Use the qualified surrogate for 30–50 independent fresh
   histories with matched controls; reserve the 120-cubed solver for a prespecified
   subset including difficult/failed cases. Report history-level rates, effect
   sizes and intervals, surrogate disagreement and censoring. More branches,
   cells or source clocks do not increase the number of histories.

## Working rules

- Use the parameterized [frozen assay framework](../embryo/frozen_assays.py) for
  new CPU assays; extend it for full-network continuation instead of creating a
  new solver module for each experiment. Historical pinned modules remain
  reproducible; migration/deprecation proceeds after equivalence checks.
- Use the qualified optimized GPU backend for selected moving audits. New
  simulation data go under
  `/mnt/data4/Documents/Python/embryogenesis-simulation/output`.
- State expected discriminating outcomes, numeric gates and stopping rules
  before each run. Prefer inexpensive theory/data checks before long runs.
  Do not launch another memory refinement unless it changes one of the decisions
  above. Reuse validated small inputs instead of repeatedly rehashing unrelated
  large archives; pin the exact inputs actually consumed.
- Lead the README with fresh-origin evidence, about five core claims and open
  failures. The historical no-carry ledger remains visibly separate. Manuscript
  updates should follow accepted results and distinguish conditional behavior
  from autonomous identity, lineage inheritance and biological validation.
