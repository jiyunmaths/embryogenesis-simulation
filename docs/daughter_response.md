# Inherited intracellular state versus initial recipient surroundings

## Question and experimental unit

Do daughters with different intracellular N/G states respond differently to the
same ligand perturbation when their initial surroundings are held fixed?
Reuse history **1101** only. Mothers, daughters, branches, source clocks, pulses
and solver repeats are nested observations, not independent histories. This
tests a finite-window behavioral distinction, not biological lineage commitment.

The [complete checkpoint qualification](regulatory_checkpoint_assessment.md)
passed four replay paths, twenty-four restores and twenty sixteen-step restart
comparisons. Its original failed serialization attempt remains preserved.
This design supersedes the [planning draft](daughter_response_draft.md).
Numerical kernels, previous protocols and accepted data remain unchanged.

## Fixed selection and interventions

Use the patterned t270 endpoints from no-feedback and combined-feedback
mechanics, each at dt=0.001875 and 0.0009375. In the **no-feedback refined**
reference, classify each maternal family using the existing 0.2/0.8 N thresholds
and G condition. Require both sisters to have the same resolved class. Select
one family per class whose volume-weighted mean N is closest to that class's
median; break ties by original mother ID (distance differences within 32 floating
point spacings at max(1, median N) count as roundoff ties). Always use daughter side zero. Pin
the selected families before any pulse calculations. Retain them across branches,
clocks and no-division controls regardless of later outcomes.

At each reciprocal recipient location compare native intracellular N/G, an
exact native-copy sham, and the contrasting selected cell's N/G concentrations.
Convert the donor concentrations to amounts using the recipient's existing
volume. Preserve every other cell's state and all extracellular ligand, volumes,
conductances, secretion and uptake capacities initially. Intracellular totals
change by design and are reported. The finite ligand and every cell's chemistry
subsequently evolve; the environment is not clamped.

For each state apply zero, positive and negative instantaneous ligand pulses at
assay time zero. The amount is **20% of that recipient's native extracellular
ligand amount**, independent of the transplanted intracellular state. Within
each recipient context, all states receive exactly the same signed amount.
The rule is the same across contexts; absolute doses can differ with native
ligand and are reported. Negative pulses retain 80% of initial ligand. No dose
sweep or horizon extension follows a null result automatically.

Freeze the geometry explicitly for twelve assay units. Sample every 0.025 unit.
This yields 72 cases per stage: two mechanics branches, two source clocks, two
recipient locations, three intracellular preparations and three pulses.
Save full-network continuous N/G/F trajectories, not just high/low labels.

## Matched no-division preparations

Prepare four GPU paths from the same t258 patterned starts: no-feedback and
combined-feedback mechanics, each at both clocks, through t270. Change **only
the mothers' due times to infinity**, before any active cleavage. Keep the
accepted regulatory equations, feedback ramp, polarity convention, capacities,
fields, RNGs and numerical backends. Verify no divisions occur and all sixteen
mother IDs persist. These are developmental controls with different geometry
and cell number, not identical 32-cell environments. Use the same selected
mother IDs, not a new favorable selection.

Use PyTorch GPU arrays/matrix products and the existing optimized/custom CUDA
mechanics and geometry kernels. Four full-grid paths run sequentially on the
designated GTX1080Ti. Record native geometry, save complete initial/endpoint
checkpoints, and require endpoint restore plus sixteen resumed/uninterrupted
steps to agree exactly. Those extra steps are restart diagnostics only and are
excluded from the scientific t258–270 observation window.

Both preparations must pass the existing physical, paired-clock and independent
amount-reference checks before their frozen response assays run. Reuse the
registered limits from regulatory mechanics without relaxation: source-clock
log concentration <0.01, full/half chemistry and online/reference <0.001,
Radau/BDF and tolerance discrepancies <1e-5, continuous ligand budget <1e-8,
online budget <1e-10, and the existing phase/volume/transport/polarity gates.
No event or observation may be omitted. A failed control remains failed.

## Frozen numerical checks and accounting

Export the compensated represented amounts (amount minus correction), rounded
once to float64 for the independent adaptive CPU solve. Record the original
amounts/corrections and the export discrepancy. Preserve the full source
checkpoint and its accumulated budgets. The frozen assay has a new accounting
window; include the signed external pulse explicitly in its ligand balance.

Use the existing NumPy amount kernel with analytic Jacobian, Radau and BDF at
both rtol/atol pairs 1e-9/1e-11 and 1e-10/1e-12. Absolute tolerances are scaled
by cell/extracellular volumes; max_step=0.025. Test the augmented equations
against the separately implemented amount reference. Require positive internal
and sampled states, no clipping, budget residual <1e-8, and solver/tolerance
agreement <1e-5 in maximum absolute log concentration over the full network.
Native-copy shams must reproduce their native counterpart exactly for each
solver/tolerance/pulse. Source-clock trajectories must agree within 0.01 after
ancestry matching. Failures stop the relevant stage and remain visible.

Eight CPU workers use one BLAS thread each. There are 288 adaptive integrations
per stage, 576 across daughters and qualified undivided mothers; these are
computational repeats, not biological replicas. Keep existing source paths
and hashes immutable; new output goes to data4 under `studies/daughter-response`.

## Registered interpretation

For each pulse compute the target's log N and log G changes relative to its
**own same-intracellular-state, no-pulse trajectory**. This subtracts relaxation
caused by transplantation. The primary scalar is the mean signed change of
log(N/G) over the first unit; also report peak responses, endpoint recovery,
unchallenged state retention and full endpoint profile assignments at all three
existing thresholds (0.15/0.85, 0.2/0.8, 0.25/0.75). Intermediate profiles stay
intermediate. Do not choose a threshold after looking at the results.

Compare the crossed-state and native-state primary responses within each
recipient. A resolved distinction must have the same sign at both source clocks
and exceed both 0.01 and five times the largest solver/tolerance or source-clock
discrepancy in that effect. Failure to clear this bound means unresolved or null
under this dose/window, not equivalence. Categorical claims additionally require
agreement of endpoint labels across solvers, tolerances and clocks.

Compare native maternal and daughter responses by the pinned family labels,
reporting the difference in environment and cell number. Similar responses do
not prove that division caused inheritance; transferred-state response differences
do not establish autonomous memory because secretion and neighbors can respond.
The first objective is to distinguish copied birth concentrations from a
measurable inherited-state contribution to behavior. Only a decision-relevant,
qualified result should motivate a small moving confirmation, not a broader grid.

The coordinator runs the daughter CPU screen, prepares and validates the four
no-division controls, then runs the mother screen and matched summary. It does
not launch a new moving challenge, longer window or new developmental history.
