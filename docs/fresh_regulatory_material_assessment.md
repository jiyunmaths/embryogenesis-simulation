# Material feedback during development: contacts change, formation persists

Reviewed 31 October 2026. **The material-only branch has scoped aggregate
numerical acceptance in one fresh history, 1201.** Its two GPU trajectories
and eight independent chemical references are complete. Material feedback
modestly changes contact organization, with the same profile-coexistence onset,
final 16 N-high/16 G-high split and final lineage assignments as feedback off.
This branch does not demonstrate broad sorting, a new axis or inherited identity.
The polarity-only and combined branches have not run.

[Registered design](fresh_regulatory_mechanics_controls.md) ·
[Initial-signature recovery](fresh_regulatory_mechanics_controls_restart.md) ·
[Completed saved-data audit](../archive/study-reviews/2026-10-31-fresh-regulatory-material/review.json) ·
[Read-only audit execution record](../archive/study-reviews/2026-10-31-fresh-regulatory-material/execution-record.json)

## Completion and reporting failure

Both material paths reach t=24 with 32 cells, 31 completed divisions and no
active furrows. Their elapsed times are 98.1 and 193.1 minutes. All eight
Radau/BDF references finish and pass their individual checks. The coordinator
then stops at **23:46:43 EDT on 30 October**, after about 5 hours 20 minutes,
while attempting to save the timestep comparison. NumPy boolean scalars in
the comparison dictionary are not serializable by its JSON writer. Thus the
six-path study is operationally failed/incomplete, with **2/6 GPU paths and
8/24 CPU references complete**. No workers remain.

For this assessment, a separate output-only adapter runs the pinned auditor
unchanged, converts NumPy scalars to their Python equivalents, and redirects
only its two registered output files into a new review directory. Scalar
round-trip, false-flag preservation, source protection, overwrite rejection and
unregistered-output rejection were checked first. No solver, simulation,
scientific assertion or tolerance changes. No integration is repeated and no
new job is launched. The failed coordinator status, protocol, launch and log
retain their original hashes. Its automatic continuation remains unrepaired.

The completed audit verifies 300 protocol/source pins and 65 result/provenance
artifacts, reconstructs all observations, event maps, native reference outputs,
budgets, profiles, spectra and clock comparisons, and checks streamed internal
state witnesses. The eight references checked 3,902,406 accepted/initial internal
states in total. Acceptance here applies to this finished branch and the
aggregate measurements below; it does not mark the full experiment complete.

## Numerical evidence

| Check | Observed maximum | Registered limit |
| --- | ---: | ---: |
| Native-knot solver/tolerance log discrepancy, 12/12 comparisons pass | 1.856e-6 | 1e-5 |
| Online versus independent reference log discrepancy | 1.743e-6 | 0.001 |
| Whole-window log-distribution difference between mechanics clocks | 0.003015 | 0.01 |
| SD(log N) difference between mechanics clocks | 0.002118 | 0.005 |
| Relative transport-spectrum difference | 0.004144 | 0.01 |
| Relative axis-ratio difference | 0.000762 | 0.01 |
| Relative whole-amount difference | 0.002951 | 0.005 |
| Endpoint occupied-field maximum difference | 0.002122 | 0.01 |
| Address-matched division-time difference | 0.002227 | 0.05 |
| Independent ligand-budget residual | 7.039e-14 | 1e-8 |
| Birth concentration log discontinuity | 1.990e-9 | 1e-7 |

Volume, positivity, conservative transport, cell connectivity, boundary,
division, exact restart and force-prefix gates also pass. Maximum volume error
is 2.101%, below 5%; the minimum equivalent radius is 6.687 voxels, above four.
All fourteen saved checkpoint probes pass. Reference worker memory peaks are
about 1.15 GiB at the fine clock and 2.20 GiB at the refined clock.

**Cell-specific trajectory qualification still fails.** Maximum lineage-matched
log-concentration disagreement is 0.03133 against the 0.01 criterion; at the
endpoint it remains 0.01901. Primary-threshold labels agree across clocks at
all observations, but the strict threshold differs for one cell at t=22.05,
and the loose threshold for one cell at each of t=16.95, 17.70 and 19.80.
All endpoint labels agree. Agreement of endpoint classes therefore does not
establish reproducibility of each cell's continuous trajectory.

## Scientific comparison with feedback off

Material feedback uses c_gamma=0.25, c_A=0.35 and chi=0. Chemistry and mechanics
co-evolve from the same unpatterned zygote and matched lineage-keyed inputs.
The comparison reuses the qualified feedback-off paths at each mechanics clock.

| Endpoint/readout | Fine clock | Refined clock |
| --- | ---: | ---: |
| Profiles in material and feedback-off branches, every threshold | 16 N-high / 16 G-high | 16 N-high / 16 G-high |
| Primary onset in both branches | 18.15 | 18.15 |
| Primary persistence confirmation in both branches | 19.20 | 19.20 |
| Material SD(log N) | 2.816627 | 2.817989 |
| Feedback-off SD(log N) | 2.813926 | 2.815274 |
| Material total-conductance change relative to feedback off | +1.0148% | +1.0119% |
| Material axis-ratio change relative to feedback off | +0.03383% | +0.02834% |
| Material Moran I, all contacts | 0.12002 | 0.11978 |
| Feedback-off Moran I, all contacts | 0.05923 | 0.05930 |
| Material Moran I, excluding sister contacts | -0.18327 | -0.18356 |
| Feedback-off Moran I, excluding sister contacts | -0.24840 | -0.24812 |

Every final lineage-matched profile assignment agrees with feedback off at all
three thresholds. Strict-threshold onset is 18.60 and loose-threshold onset
17.70 in both branches and both clocks. Continuous chemistry is not identical:
the largest whole-window SD(log N) changes are 0.006781/0.006832, and maximum
species log-distribution distances are 0.008373/0.008635. These are descriptive
paired effects; this stage registers no new effect-size or population
significance threshold, and another assay's 0.01 floor is not imported here.

The increased Moran I is consistent with a change in contact-weighted chemical
organization. Its persistence below zero when sister contacts are excluded
does not establish broad sorting. The very small axis-ratio change does not
establish an additional tissue axis. This is a bounded result at one material
law and parameter point, not evidence that mechanics generally cannot organize
shape or influence differentiation.

## What remains open

The final divisions occur at t=15.3551/15.3531, before profile coexistence.
All dividing mothers are intermediate at every registered threshold, yielding
zero eligible resolved-mother inheritance observations. Formation after the
cell-count cap remains distinct from formation during proliferation.

The immediate continuation is to apply the output-only serialization recovery
to the coordinator/auditor, reuse these completed paths and references, and
execute the four remaining polarity-only/combined GPU paths with their sixteen
references. Their results are needed to separate material feedback from
polarity-dependent mechanics. Reserved histories 1202/1203, inheritance during
ongoing pattern formation, spatial sensitivity and biological identity remain
separate later questions. No remaining branch was launched by this review.
