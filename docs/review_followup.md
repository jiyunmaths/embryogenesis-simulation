# CPU checks of the review's reduced chemistry and contact mechanics

This prospective, bounded diagnostic study runs alongside the existing moving
identity-cue GPU pilot. It changes none of that pilot's code, inputs, numerical
gates, service settings or interpretation. New work uses at most two CPU workers,
single-thread numerical libraries, lower scheduling priority and an 8 GiB memory
cap. GPU devices are hidden from the new service.

All new numerical data are written under
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/review-followup-20261106`.
The original exploratory review scripts and logs are preserved byte-for-byte in
[the source archive](../archive/study-reviews/2026-11-06-claude-review-source/README.md),
with original paths and SHA-256 hashes. Preservation does not validate their results.

## Full ligand dynamics versus the quasi-steady reduction

Use the first recorded intact 32-cell observation in the feedback-off control
of histories 1201, 1202 and 1203, at both original source timesteps. Extract
actual cell volumes, conductances, secretion/uptake capacities and compensated
N/G/F amounts. These are frozen chemical preparations, not resumable mechanical
checkpoints or new developmental histories. Three histories are the replication
units; cells, interventions, source clocks and solver variants remain nested.

Every full-model intervention starts with exactly the same represented source
state. Changes in secretion or regulator production occur acutely at assay
time zero. They are **not germline knockout or heterozygote simulations**.
No genotype-specific equilibrium or artificial near-zero initial floor is used.

Let V be cell volume, E=eta V extracellular capacity, Q=EF ligand amount,
K_g the symmetric conductance Laplacian and
H=diag(theta E+u)+ell^2 K_g. Full dynamics retain

$$
\tau_F\dot Q=\operatorname{diag}(q)N-HF,\qquad F=Q/E.
$$

The reduction substitutes F_QS=H^(-1) diag(q) N without row normalization.
Its initial ligand projection is explicit and is not used to reset full-model
ligand. QS reconstructed ligand is an algebraic output, not a conserved stock.

N/G receive S=s(F+F_ext). Signal blockade changes reception, while existing
ligand, secretion, degradation, uptake and exchange continue. F_ext is a held
input offset; it does not inject ligand amount. This diagnostic is distinct
from the finite evolving reservoir in the registered moving-cue study.

Register eleven arms before running them:

| Arm | Acute change or perceived-signal schedule | Assay endpoint |
| --- | --- | ---: |
| Native | No intervention | 44 |
| q-half | Secretion capacity multiplied by 0.5 | 44 |
| g-half | G production multiplied by 0.5 | 44 |
| q-zero | Secretion removed, existing full-model F retained | 44 |
| g-zero | G production removed | 44 |
| q-zero + 4 | Secretion removed; held reception offset 4 | 44 |
| q-zero + 5 | Secretion removed; held reception offset 5 | 44 |
| Early high | Offset 50 during 0–5, followed by 15 units without offset | 20 |
| Early block | Reception scale zero during 0–5, then normal for 15 units | 20 |
| Late high | Native for 24, offset 50 during 24–29, recovery to 44 | 44 |
| Late block | Native for 24, reception scale zero during 24–29, recovery to 44 | 44 |

“Early” and “late” mean chemical assay age on a fixed graph. They do not map to
embryological stages, maturation or irreversible commitment. Input doses remain
dimensionless and are not calibrated drug or ligand concentrations.

Each of six sources receives both formulations and four independent solver
variants: Radau/BDF at rtol/atol 1e-10/1e-12 and 1e-12/1e-14. This is 528
integrations. Retain actual internal and sampled states, actual F, perceived S,
three-threshold profiles, threshold margins and solver statistics. Sample at
0.15 units and exact phase boundaries, the beginning of the last unit and the
source's elapsed time corresponding to the original moving t=24 observation.

Acceptance requires solver success, finite state, no clipping, raw concentration
excursions no lower than -1e-10, full-model ligand budget error below 1e-8 and
QS algebraic residual below 1e-12. Knockouts approach true zeros: independent
solver agreement uses max |x-y|/max(1,|x|,|y|) below 1e-6 and unchanged joint N/G
classification at all three thresholds. Positive-component log discrepancies
are supplemental, with all excluded near-zero comparisons counted. Failures
remain visible; no tolerance, dose, sampling window or horizon is adjusted.

Primary comparisons report full-versus-QS continuous N/G separation, profile
discordance, actual/sensed ligand, exposure-end response and final-unit behavior
relative to the corresponding native path. A discrepancy between formulations
is a scientific result, not a numerical acceptance failure. Source-clock
agreement is evaluated separately with a 0.01 mixed-error screen and categorical
concordance. Baseline agreement with original moving t=24 classes is descriptive.
Endpoint stationarity and late change are reported separately from profile labels;
settled state is not required for numerical acceptance. No fit, commitment rule,
noise prescription, ablation panel or additional parameter search is introduced.

## Small three-dimensional compaction pilot

Use the existing NumPy `ReferenceDevelopment.mechanical_step`, including phase
carry, on synthetic doublets and an eight-cell cube. Advance mechanics alone:
constant gamma=1, adhesion=4, repulsion=3, volume stiffness=12, epsilon=0.085.
Chemistry, polarity forcing and division remain inactive. No new force kernel,
sharp-interface approximation or GPU sharing is introduced.

The box is [-2.24,2.24]^3. Two doublets have target equivalent occupancy radii
0.4 and 0.2; the cube has eight cells of radius 0.4. Represented initial volumes
match the declared targets, with touching nominal centers. The radius of the
initial analytic phase profile is recorded separately. Repeat each preparation
at dt=0.001875 and 0.0009375 on grid 120. Repeat the radius-0.2 doublet on grid
160 at both steps, giving eight paths. These are new diagnostic timestep tests,
not a transfer of qualification from the mature GPU model.

Stop at time 1.5 and observe every 0.075. There is no automatic extension to
obtain equilibrium or a desired contact angle. Eight-step engineering probes
precede the bounded paths and record measured CPU cost and memory.

Save end fields/carry, targets, volumes, centers, peak phase, interface crest,
energy terms, contact proxies, connectivity and boundary occupancy. Any angle
must come from a resolved finite-cell contact geometry with its convention
recorded. If no shared phi=0.5 contact can be resolved, return an unavailable
angle and the reason; never substitute 2 acos(alpha) from a planar energy.

Numerical screens require finite phase/carry, no clipping, per-cell volume error
below 5%, connected phi>=0.5 cell cores, radius at least four voxels and boundary
occupancy below 1e-8. Same-grid clock comparisons require effective-field
disagreement below 0.01, volume difference below 0.5% and center difference below
1% of the declared radius. Energy, interface crest and contact observables are
reported alongside their discrepancies. Cross-grid comparisons use matched
physical observables, not direct unequal-grid array subtraction.

A numerical pass does not imply mechanical realism, resolved contacts or
equilibrium. Report residual dynamics and unavailable observables. Changing
epsilon, fitting adhesion, introducing fate locking, or implementing a cheaper
mechanical surrogate requires a subsequent explicit decision.
