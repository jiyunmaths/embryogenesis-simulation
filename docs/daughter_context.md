# Do post-division profiles persist in opposite chemical contexts?

Registered 5 November 2026, before the challenge integrations. The
[whole-generation experiment](whole_generation_memory_recovery_assessment.md)
demonstrates profile formation during a complete 32-to-64 wave in history
1203, material feedback with chi=0. Its full individual-cell trajectory gate
remains failed despite matching endpoint and delayed-readout classes. The
next question is whether a measured N/G state persists in a different local
chemical context, or returns toward the recipient's untreated state.

## Source and intervention

Use the audited **t=24 endpoints**, at both source timesteps, of the completed
64-cell division paths and the matched 32-cell no-division controls. Hash
each complete checkpoint against the saved-data review before export. Retain
all N/G/ligand amounts, inherited secretion/uptake capacities, cell volumes,
conductances and kinetic parameters. Compensated amounts are exported as
their represented value, raw minus correction, rounded once to float64;
the relative export change must be at most 1e-13. Preserve the original
accounting state as provenance and start a declared incremental budget window.

Freeze geometry and cell number for this assay. **Ligand remains finite and
evolving** under the existing secretion, clearance and conservative exchange
equations; no bath is imposed. This is a CPU assay of the accepted amount
model, with no change to the PyTorch/custom CUDA developmental backend.

In each refined-clock endpoint, sort N-high and G-high lineage addresses
separately, then zip the two lists. Require resolution at all three existing
thresholds and agreement of the same initial classes at the other clock.
Use **all 64 daughters**, giving 32 opposite-profile pairs, and all 32
undivided counterparts, giving sixteen pairs. Verify that each daughter pair
maps to its declared maternal pair. Pairing never reads a challenge outcome;
lineages with earlier transient classification disagreements stay included.

For one pair at a time, exchange **intracellular N/G concentrations** in both
directions. Reconstruct each incoming amount using the recipient volume.
Keep all extracellular ligand amounts, geometry, capacities and other cells'
initial states unchanged. The N/G amount change caused by unequal volumes is
recorded explicitly; this state-replacement intervention is not claimed to
conserve total N/G amount or move a physical cell. Include separate native
and literal self-copy sham controls for every source snapshot. Shared native
controls are reused across pairs; perturbations are never cumulative.

## Fixed scope and numerical gates

Run for **twelve model-time units**, sampling every 0.05; use the final unit
for late-window averages. Do not extend the window or add stronger challenges
after seeing an outcome. There are 104 contexts (four source snapshots,
native/sham plus sixteen or thirty-two exchanges) and **520 integrations**:
Radau/BDF at rtol=1e-10 and 1e-12, with atol=rtol/100, plus an independently
written concentration-form Radau reference at the tighter tolerance. Maximum
step is 0.025. Save sampled states and every accepted internal state.

Every integration must remain positive and finite without clipping. Audit
incremental ligand production, bulk degradation and uptake, including internal
states, at relative error <1e-8. Native and sham trajectories must match
bitwise for each variant. Require maximum sampled log disagreement <1e-5
across the five solver/formulation variants and identical endpoint classes
at each declared threshold. The amount equations and analytic Jacobian are
the existing accepted implementation; direct concentration equations and
finite-difference Jacobian checks provide the independent formulation control.

Within each cell-number group, compare matching lineages between source
clocks. Endpoint claims require full sampled-trajectory log disagreement
<0.01, endpoint-class agreement and passing baseline controls. Report every
excluded context rather than converting numerical failures into biological
outcomes. Transient categorical disagreements are recorded separately; no
new comparison repairs the earlier moving-trajectory gate. An integration
or provenance failure stops execution; a paired scientific qualification
failure is retained as an exclusion while the fixed cohort is completed.

## Readouts and interpretation

For each challenged recipient, compare its N/G trajectory with the matched
native recipient and native donor trajectories. Define

$$
z_i(t)=\lVert\log\mathbf u_i^{\mathrm{exchange}}(t)
 -\log\mathbf u_i^{\mathrm{native}}(t)\rVert_2
 -\lVert\log\mathbf u_i^{\mathrm{exchange}}(t)
 -\log\mathbf u_j^{\mathrm{native}}(t)\rVert_2,
\qquad \mathbf u=(N,G).
$$

Here i is the recipient and j its donor. Positive z means donor-nearer;
negative z means recipient-nearer. Evaluate the endpoint and final-unit mean.
Resolve a direction only when both source clocks have the same sign and both
magnitudes exceed max(0.01, five times the larger of solver uncertainty and
source-clock discrepancy). Keep continuous nearness separate from categorical
profile retention: an intermediate cell can be donor-nearer without retaining
a resolved profile. Classify endpoints at 0.15/0.85, 0.2/0.8 and 0.25/0.75;
show whether untreated donor/recipient classes themselves remain stable.

Compare corresponding daughter and undivided-mother responses with the same
paired uncertainty rule. This is a developmental-context comparison: geometry,
cell number, chemical levels and contacts differ, so it does not isolate
division as the cause. Do not count the two daughters, two clocks, five solvers
or multiple contexts as independent developmental histories.

The possible conclusions are finite-window state persistence, recipient-context
recovery, intermediate/unresolved profiles, or numerically excluded contexts.
Even donor-like persistence occurs in a coupled system whose ligand can adapt;
it does not establish ligand-independent autonomy, irreversible commitment,
biological identity or multigeneration inheritance. This is one reused history,
with zero new histories and no new moving-mechanics run.

## Execution and storage

Use eight single-thread CPU workers, a 48-GiB/no-swap service and 12-GiB
per-worker address-space limits. Require focused intervention, Jacobian,
independent-formulation, actual spawned-worker and assessment tests before
launch. Pin source exports, code and protocol; preserve failures. A separate
saved-array audit verifies all output hashes, intervention semantics, budgets,
solver/source-clock comparisons and reported outcomes before assessment.
New data go to data4 `output/studies/whole-generation-context-h1203`.
Run status belongs in the lab notebook; no favorable outcome is assumed.
