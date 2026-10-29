# Regulatory feedback during one generation of division

## Question and fixed comparison

Does regulatory activity change the formation or retention of contrasting
profiles through its effects on cell mechanics, and does polarity modify that
effect? Use the accepted history-1101 geometry at physical time 258 and the
same N/G/F near-uniform and patterned preparations. Stop at physical time 270,
even if an intervention delays division. This is a mature-state intervention
on one existing history, not a new zygote or population sample.

| Branch | Activity–tension contrast | Activity–adhesion contrast | Polarity contrast |
| --- | ---: | ---: | ---: |
| One-way control | 0 | 0 | 0 |
| Regulatory material feedback | 0.25 | 0.35 | 0 |
| Polarity only | 0 | 0 | 0.35 |
| Combined | 0.25 | 0.35 | 0.35 |

Both preparations are run at dt=0.001875 and 0.0009375. Where regulatory
chemistry does not affect geometry, the preparations share one mechanical
path. Where it does, each preparation drives its own path: twelve mechanical
trajectories in total. Paired runs are sequential on the designated GTX1080Ti.
No simultaneous full-grid jobs compete for that GPU.

## Declared material and polarity laws

Let N* be the homogeneous equilibrium of the initial N/G/F circuit, computed
from its unchanged parameters. Define continuous response r=tanh(log(N/N*)).
No profile threshold or identity label enters mechanics. With a prescribed
smooth switch-on s(t),

$$
\gamma_i^0=\gamma_0(1+s c_\gamma r_i),\qquad
A_{ij}=A_0(1+s c_A r_i r_j),\qquad
\gamma_i(\mathbf x)=\gamma_i^0[1-s\chi\mathbf p_i\cdot\widehat{\mathbf r}_i(\mathbf x)].
$$

Thus higher N raises baseline tension; like-signed responses increase contact
attraction. This is an illustrative constitutive hypothesis, not a fitted
Nanog/Gata6 mechanical law. Contrasts stay below one, so coefficients remain
positive. The existing polarity sign lowers the modeled apical-side tension;
it is not asserted to reproduce embryonic compaction. The common ramp is
s=3u²-2u³ with u bounded to [0,1], u=(t-258)/0.3. Mature chemical preparations
and their switch-on remain explicit interventions.

Polarity evolves from exposed cortex, neighbor alignment and saturation, with
its chemical drive fixed to one in every branch. It does not read regulatory
N or the retained legacy GM activities. Initial polarity is identical across
branches. GM variables continue only as diagnostic passengers. This prevents
an unregistered GM-to-polarity-to-mechanics feedback path. In the one-way
control, polarity does not enter mechanics or the shape-directed cleavage
axis; its geometry and regulatory chemistry must reproduce the accepted path
exactly even though its diagnostic polarity trajectory changes.

Material coefficients read the previous completed half-interval regulatory
solution at the beginning of each mechanical step. Geometry and conservative
chemistry then advance using the accepted causal update and realized division
map. The full-interval chemistry path is a same-geometry accuracy diagnostic,
not a second independently coupled mechanical path. Paired mechanical timesteps
test the complete feedback splitting. Secretion/uptake inheritance, zero
regulatory partition noise and one-generation cleavage rules are unchanged.

## Ordered numerical checks

Keep all previously qualified modules and CUDA sources unchanged. Use a separate
opt-in adapter with PyTorch amount arrays/matrix products and the accepted
custom CUDA mechanics, geometry, polarity and cleavage kernels.

1. Unit-test the response, positive bounds, passive limit, ramp and rejection
   of ambiguous batched feedback drivers. Reuse the accepted amount tests.
2. Before full runs, compare eight-step actual-start and active-cleavage probes
   against the original general CUDA force implementation for every branch,
   preparation and clock. Require phase, effective phase, N/G/F and polarity
   differences <1e-5. The active ring kernel is unchanged; this probe checks its
   wiring, not a new independent qualification of that kernel. Check the
   zero-coupling mechanical/regulatory path against the original online adapter,
   excluding only the intentionally changed polarity. Perturb legacy GM in a
   combined-branch prefix and require identical geometry, polarity and N/G/F.
3. Run one-way control pairs first and require exact accepted geometry,
   event and regulatory observations plus complete endpoint phase/carry
   reproduction. Run polarity-only, material and combined pairs afterwards.
4. Every step retains existing physical gates: volume error <5%, radius >=4
   voxels, no phase clipping, finite corrections, positive chemicals, legacy
   dilution accounting <=2e-14. Each observation checks boundary occupancy
   <0.01, connected nondividing cells, connected transport graph and conservative
   transport residual <=1e-10. Existing division quality gates remain unchanged.
5. After each pair, audit N/G/F independently on its own saved native geometry
   using the accepted amount-form Radau/BDF method at both registered tolerances.
   Require solver and tolerance agreement <1e-5, online and full/half chemistry
   differences <0.001, ligand budget <1e-8 (online <1e-10), event amounts <1e-10,
   birth concentration/volume adjustment <1e-7. Eight CPU workers may audit
   saved arrays; no GPU rerun is needed for that audit.
6. Retain the inheritance pilot's paired-clock limits: log concentration and
   polarity 0.01, relative volume 0.005, relative transport 0.01, whole amount
   and ancestor-weighted concentration 0.005/0.01, final effective phase 0.02,
   event timing 0.05. Compare by original mother and daughter side, not assigned
   IDs. Permit at most sixteen unmatched observations around differing event
   times and a one-cell count difference, reporting all exclusions. Require
   identical divided-mother sets at the endpoint. Also require axis-ratio
   relative difference <0.01 and fixed/evolving Moran-I differences <0.005,
   including family-aggregated scores. Moran comparisons use matching ancestry
   partitions; event-adjacent exclusions are reported with the other unmatched
   observations. A defined/undefined Moran mismatch fails the comparison.

Stop the queue on an execution, physical or numerical failure. Preserve all
evidence; do not relax gates or lengthen the window. Failure to complete every
division by time 270 is reported as an intervention outcome, not silently
repaired by extending the run. Conditional birth/inheritance measurements are
censored when daughters do not exist. No additional history or stronger sweep
starts automatically. Checkpoint/resume remains unsupported; final field files
are diagnostics, not restorable checkpoints.

## Measurements and interpretation

Save native volumes/conductances, both sides of events, observations every
0.075 units and compressed final phase/carry fields. Record N/G/F profiles at
all three existing thresholds, continuous log-N contrast, total conductance,
cell centroids, volumes, polarity, and full capped-union axis ratio. Track
endpoint daughter profiles relative to their initial mother, retaining
unresolved profiles and incomplete divisions.

Report evolving-score and initial-maternal-score Moran's I. Also aggregate
conductances by original mother and exclude within-family edges: ordinary
cell-level I can increase simply because division adds like-state sister
contacts. These are descriptive statistics, not proof of sorting. Compare
feedback minus control separately at chi=0 and chi=0.35, then their difference
to describe the interaction. Differences in division timing are part of the
total intervention effect, not matched fixed-graph effects.

The short window cannot establish durable shape organization, autonomous
identity or biological lineage commitment. A null result is valid. State
explicitly that the experiment uses one history, with preparations, cells,
timesteps and branches nested within it.
