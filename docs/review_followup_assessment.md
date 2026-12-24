# Assessment of the CPU review follow-up

Assessed 7 November 2026 (UTC), against the unchanged
[prospective protocol](review_followup.md). This review uses saved outputs and
independent read-only reconstruction; it does not rerun, extend or retune a case.

Data root:
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/review-followup-20261106`.
The production `status.json`, `review.json`, source snapshots, per-case results
and raw sampled/internal arrays remain unchanged.

## Completion and acceptance

All **528 chemical integrations and eight mechanical paths completed**, in
4,073.96 seconds (1 h 7 min 54 s). The registered panel is **not accepted**.
The three existing developmental histories (1201–1203) are the replication
units; source timesteps, 32 cells, interventions and solver repeats are nested.

There is one failed independent-solver condition:
`phenotype/h1203_fine/q_zero_F4/full`. BDF at the original tolerances differs
from tighter Radau by **1.273134e-6**, exceeding the registered **1e-6** mixed
absolute/relative tolerance. The maximum occurs at elapsed assay time 8.7,
in G for lineage address `11110`. Three pairs involving the original BDF
solution fail; all categorical comparisons agree at all three thresholds.
Retain the numerical failure. Do not drop that solver or relax the gate.
The other **131/132 source × intervention × formulation conditions** pass
their independent-solver comparisons.

Every individual integration passes its finite-state, allowed-negativity,
no-clipping and applicable budget/algebraic checks. Maximum ligand-budget
error is 4.17317e-14; maximum quasi-steady algebraic residual is 1.54043e-14.
The minimum raw concentration is -4.759e-24, retained without clipping and
within the registered -1e-10 bound. Independent checks rehashed all 308
protocol pins, 1,056 phenotype NPZ/JSON files and 12 source/protocol hashes;
they match the saved declarations.

**Source-timestep robustness is a separate, more substantial limitation.**
Only 13/33 full-model and 11/33 quasi-steady case/history comparisons pass the
registered whole-trajectory continuous and categorical screen. Initial
source differences are small (maximum mixed concentration differences
0.000641, 0.000560 and 0.000329 for histories 1201–1203), but some grow during
pattern selection. `q_half`, `q_zero` and `g_zero` pass this screen in every
history and both formulations. Primary endpoint labels agree in 65/66
source-clock comparisons, which does not repair failed trajectory checks.
The sole primary endpoint disagreement is history 1203, full `q_zero_F4`:
7 N-high/25 G-high versus 8/24. Its maximum source-clock mixed error is 0.9973,
a different and much larger effect than the solver discrepancy above.

## Full ligand dynamics can select a different pattern from the reduction

The primary labels use the existing joint classifier: N-high requires
N > 0.8 N_max and G < G_uniform; G-high requires N < 0.2 N_max and
G > G_uniform; other states are intermediate. N_max is the model's
production-limited N scale, and G_uniform is the homogeneous reference G.
Two additional threshold pairs, 0.15/0.85 and 0.25/0.75, remain part of the
registered comparisons. Labels describe regulator profiles, not demonstrated
biological lineages or irreversible identities.

In the secretion-off arm with held reception offset 4, primary endpoint counts
are as follows. Counts are N-high/G-high; these endpoints have no intermediates.

| History | Full ligand dynamics | Quasi-steady ligand |
| --- | --- | --- |
| 1201, both source clocks | 6/26 | 28/4 |
| 1202, both source clocks | 6/26 | 32/0 |
| 1203, fine source | 7/25, numerically unqualified | 30/2 |
| 1203, refined source | 8/24 | 30/2 |

Full dynamics retain the inherited ligand stock: initial actual F is
approximately 4.18–4.25, giving perceived signal S approximately 8.18–8.25
after adding the reception offset. The quasi-steady projection instead makes
actual F immediately zero when secretion is removed, giving S=4. In the full
model, all cells fall below the upper held-input fold only after about 0.127
time units. Both formulations eventually have actual F approximately zero
and the same held S=4, but 22–26 endpoint labels differ between formulations.
The offset-4 endpoints meet the registered stationarity residual criterion.

This supports a specific interpretation: **a short ligand-stock transient
can change which regulator states are selected**. It contradicts treating
the quasi-steady model as interchangeable with the full model for these
perturbations. It does not establish cell-autonomous memory. The consistent
endpoint differences in histories 1201 and 1202 are descriptive support;
their failed whole-trajectory source-clock gates remain visible.

Other acute perturbations show strong dose sensitivity. Halving secretion
gives 32 N-high cells in every context and formulation. Removing secretion
or G production also gives 32 N-high cells throughout. Halving G production
gives 28/4, 29/3 and 28/4 in histories 1201–1203, respectively; its trajectories
fail source-clock qualification and its endpoints fail the stationarity
criterion. Secretion off plus reception offset 5 gives 32 G-high cells.
These interventions occur after the source is exported: they are acute
perturbations, not simulated germline mutants.

## Cue responsiveness and withdrawal do not establish commitment

Every high-input arm reaches 32 G-high profiles at the end of exposure, and
every reception-block arm reaches 32 N-high profiles, for both assay ages,
both formulations and all sources. The early source is largely intermediate,
so this is instruction rather than switching 32 pre-existing resolved cells.

After 15 units of recovery from the **late** pulse, every cell has its
corresponding native endpoint label at all three thresholds. However, no
pulse-recovery endpoint passes stationarity. Full-model late-arm relative
RHS residuals are approximately 0.000739–0.00583. Endpoint label recovery
therefore does not demonstrate settled concentration recovery.

After the **early** pulse, full-model primary endpoint labels differ from
native in 3/10/5 cells for high input and 4/12/3 cells for blockade in
histories 1201/1202/1203, at both source clocks. Residuals remain approximately
0.073–0.523; last-unit log concentration changes are approximately 0.82–0.94.
These paths are still repatterning. The exploratory assertion that the same
cells return at every assay age is not confirmed by this bounded test.

Here early/late means elapsed chemical-assay age on a fixed 32-cell graph,
not embryological maturation. The reception offset changes sensed signal;
it does not add ligand stock. This differs from the finite evolving reservoir
used in the still-running moving/dividing GPU pilot.

## Mechanical calibration remains unresolved

All eight paths and all four same-grid timestep pairs pass their numerical
screens. Maximum effective-phase timestep difference is 2.60e-5. Independent
reconstruction from phase plus carry reproduces volumes and peaks exactly,
centroids within 1.1e-13, connected cell cores and two energy decompositions.

| Fine-timestep doublet endpoint | R=0.4, grid 120 | R=0.2, grid 120 | R=0.2, grid 160 |
| --- | ---: | ---: | ---: |
| Peak phase field | 0.989491 | 0.762760 | 0.764514 |
| Occupancy-volume deficit | 0.8528% | 1.7040% | 1.7060% |
| Centre separation | 0.809385 | 0.414888 | 0.414925 |
| Axial gap between phase=0.5 surfaces | 0.075862 | 0.108411 | 0.108018 |
| Independent mechanical-force maximum | 0.02535 | 0.03731 | 0.03800 |

At fixed interface width epsilon=0.085, refining the small doublet from grid
120 to 160 changes its phase peak by only 0.001755. Its low interior phase
therefore persists when this same diffuse-interface model is better resolved.
The passive, nondividing grid-120 small doublet falls from initial peak
0.92369 to 0.76276, with only 1.704% occupancy-volume loss. Low phase peaks
can arise without chemical feedback or division remapping; they are not
equivalent to severe volume collapse.

Doublet centre separation rises 1.173% at R=0.4 and 3.722% at R=0.2; the
eight-cell cube's nearest-centre distance rises 1.277%. No doublet has a
resolved shared phase=0.5 interface, so no contact angle can be reported.
This is a real absence of that interface, not just a failed angle estimator:
max(phi_1+phi_2) remains below one. No endpoint establishes equilibrium;
independent force residuals remain nonzero, and the small-cell peak changes
1.391% over the final 0.3 time units.

**Initialization caveat:** centres touch at nominal equivalent-volume radii,
but the actual initial phase=0.5 surfaces already have gaps of approximately
0.02329 (large cells) and 0.04639 (small cells). These paths consequently do
not establish whether a supplied, resolved contact would relax to an embryo-like
angle. The unperturbed symmetric cube also does not test axis selection or
sorting. Numerical acceptance here is not validation of biological compaction.

## Consequences and next decisions

1. Retain full ligand dynamics for scientific perturbation assays; a reduction
   must demonstrate that it preserves the relevant basin selection, not just
   native endpoint counts. A prospective matched-ligand-initialization control
   would isolate how much of the offset-4 difference comes from the QS projection.
2. Preserve the failed history-1203 condition and separate solver error from
   developmental-source sensitivity. Any follow-up refinement must keep the
   original failure rather than replace it with a preferred solver or horizon.
3. Before inferring shape mechanisms, calibrate isolated cells and doublets
   prepared with actual phase=0.5 tangency and modest overlap, alongside this
   separated preparation. Measure force balance and resolved contact geometry;
   vary epsilon/R separately from grid spacing.
4. Do not claim autonomous identity, commitment, biological age dependence or
   complete profile recovery from these frozen-geometry tests.

No follow-up is launched by this assessment. The existing GPU study
`moving-identity-cue-h1203` was left running unchanged. At 03:28:52 UTC its
first no-division/sham path was complete and its refined sham path was at
t=29.83289 of 30. Cue and division comparisons were not yet available.
