# Regulatory development from fresh zygotes

## Question and staged scope

Can continuously active intracellular N/G regulation and finite extracellular
ligand transport generate different expression profiles from a single unpatterned
zygote while cells continue dividing? Does regulatory material feedback or
polarity-dependent mechanics change formation, inheritance or tissue shape?
The [common-input control](common_ligand_assessment.md) established finite-window
state dependence in a reused mature history; it did not answer these questions.

Reserve three previously unused histories, **1201, 1202 and 1203**, after scanning
recorded local protocols/configurations. A history is the experimental unit.
The inventory records inaccessible paths explicitly: the old data2 study path
currently returns an I/O error, so its contents cannot be independently checked.
Reservations refer to accessible records and the new lineage-keyed random law.
The full planned comparison has four mechanical branches and two timesteps per
history: 24 numerical paths, three histories. The **first executable stage** is
the prespecified history-1201, feedback-off pair through 1–32 cells. It checks
the new initial condition and successive generations before applying the full
factorial comparison. A failed or nonorganizing history is not replaced.
Completion of this pilot does not automatically launch the other 22 paths;
its numerical and scientific assessment determines readiness. No long memory
extension or new backend optimization campaign is part of this stage.

## Model and controls

Retain the accepted N/G/F equations, amount-based ligand transport, secretion,
uptake, clearance, conservative birth maps, phase-carry mechanics and progressive
cleavage. The primary regulatory birth map adds no partition noise. Legacy GM
variables remain inert diagnostic passengers; they do not drive polarity,
material coefficients or cleavage orientation. No fate labels enter dynamics.

| Branch | N-dependent tension | N-dependent adhesion | Polarity tension |
| --- | ---: | ---: | ---: |
| Feedback off | 0 | 0 | 0 |
| Material | 0.25 | 0.35 | 0 |
| Polarity | 0 | 0 | 0.35 |
| Combined | 0.25 | 0.35 | 0.35 |

The continuous material response remains tanh(log(N/N*)); no observed high/low
class changes material properties. Polarity evolves with unit chemical drive.
The existing smooth 0.3-unit coefficient ramp starts at time zero in all branches.
The polarity law remains phenomenological: it is not a Hippo/YAP regulatory
model, asymmetric apical-domain inheritance or a calibrated compaction law.
Chemistry reads polarity only indirectly through geometry and transport.

Start with one analytic radius-0.8 cell, interface width 0.085, domain half-width
2.24 and grid 120 cubed. Use the integrated continuous target-volume convention
of the accepted fresh-zygote study. N/G/F begin at the homogeneous one-compartment
equilibrium of the unchanged circuit, with no localized input or supplied high/
low state. Because initial secretion q=eta V and uptake U=(1-theta)eta V,
initial ligand balance gives F=N. Polarity starts at zero. Chemistry and
mechanics run from time zero with no resets and no pause at sixteen cells.

Cell-cycle lifetimes retain interval 2.0 and uniform relative jitter 0.12;
shape-directed divisions retain the isotropic tie-break in degenerate axes.
To match stochastic inputs across controls even when event order changes, draw
each cell's lifetime and isotropic trial vector from its history and binary
lineage address. Lifetimes start at actual birth, and mechanics determines actual
abscission. Thus controls share exogenous draws but need not share event times
or orientations. This explicit random-stream convention differs from the old
event-order-dependent stream; it changes no force or regulatory equation.
The adapter preserves repeated daughter division instead of disabling it.

Stop at **physical time 24**, with a capacity of 32 cells. Record when that cap
is reached. Differences that first appear after division has stopped are
classified separately from formation during proliferation. No formation is a
valid scientific outcome if numerical checks pass. Sufficient nutrients remain
implicit in the prescribed cycle; growth, nutrient limitation and cavities are
not introduced. The whole target cell volume remains conserved across cleavage.

## Numerical gate for the first stage

Use dt=0.000234375 and 0.0001171875, the finer developmental ladder previously
needed for history 1103, not the much larger mature-tissue timestep. This is a
new scope requiring its own checks, not inherited universal qualification.
Reuse PyTorch arrays/matrix products and the existing custom CUDA mechanics,
geometry, polarity and furrow kernels through a new named adapter. Old backend
restrictions and provenance remain unchanged.

- Test the optimized force against the original CUDA force for small and mixed
  cell counts, and verify the CPU regulatory birth map through multiple generations.
- At the fresh start and actual active-furrow/multigeneration checkpoints,
  compare eight off-trajectory optimized/original-force steps within 1e-5 and
  require exact restored/uninterrupted state, including retained corrections,
  budgets, lineage, timers and native geometry. At the fresh start, also compare
  a mechanical step with the independent NumPy force and unit-drive polarity.
  This is not a full developmental CPU trajectory.
  Active-furrow prefixes exercise restart/event handling; both paths use the
  unchanged furrow kernel there, so their agreement is not an independent
  validation of ring mechanics.
- Each production step requires positive finite chemistry, zero clipping,
  volume error <5%, equivalent radius >=4 voxels, finite corrections and legacy
  dilution accounting <=2e-14. Observations require boundary occupancy <0.01,
  connected nondividing cells and a connected conservative transport graph
  (one cell is the valid one-node case). Preserve all division quality gates.
- Keep both online one/two geometry-substep chemical paths; require their
  observation/event log disagreement <0.001. Independently integrate amounts
  along **every recorded native geometry knot**, across every realized division,
  with Radau and BDF at original/tighter tolerances. Require solver/tolerance
  agreement <1e-5 and online/reference agreement <0.001. Budget, birth and
  capacity gates retain the previous regulatory values.
- Compare the two mechanics clocks at the same physical observations. Require
  chemical log-distribution Wasserstein distance <0.01, log-N SD difference
  <0.005, relative transport-spectrum and axis differences <1%, whole volume/
  amount differences <0.5%, and mean polarity-vector difference <0.01. At most
  forty observations may straddle abscission, with at most one-cell mismatch.
  Equal-count spectrum comparisons include every regular observation. Endpoint
  occupied-field maximum difference must be <0.01. Address-matched abscission
  times must differ by <0.05. Require 31 completed divisions and 32 final cells,
  with no active furrows, for completion of the proposed developmental window.

Record homologous continuous/profile differences by lineage address, but do not
infer cell-specific inheritance reproducibility from distributional agreement.
Incompatible lineage trees, threshold-dependent counts or cellwise disagreement
remain explicit limitations. Stop on a numerical/physical failure; preserve its
data and do not loosen a gate or silently extend the window.

## Measurements and later decisions

Record continuous N/G/F distributions, SD(log N), all three existing profile
thresholds and intermediate cells, geometry/transport, polarity, contact-weighted
Moran I with and without sister edges, axis ratio, lineage and division times.
For formation, report first sustained coexistence of both observed profiles over
one full model-time unit, together with the continuous contrast; include all
three threshold definitions. Declare whether that interval precedes the final
division. Do not call profile coexistence biological identity.

For inheritance, compare a resolved mother's predivision state with each
daughter at the first saved observation at least one full unit after birth
(at most 0.15 units later), excluding daughters that divide again before
that observation and reporting censoring. Birth copying alone is not retention.
Report this separately from history-level formation and shape outcomes.

After the baseline pilot passes, complete matched material/polarity controls and
the reserved independent histories under the same parameters. Before attributing
onset to resolved developmental asymmetry, include a separately pinned tiny-input
control: a single relative 1e-6, amount-conserving N redistribution between the
first two daughters, compared with the zero-noise primary trajectory. It is a
numerical sensitivity diagnostic, not imposed high/low identities or repeated
opposing daughter noise. Its event/reference accounting must be explicitly
validated before launch. It is **not executed by this first-stage coordinator**.
Spatial sensitivity of the resulting profiles and physical extracellular-route
validation remain separate open questions even if timestep checks pass.

## Execution and storage

One GPU path at a time on the GTX1080Ti; four single-thread CPU workers audit
the small-network chemical references after the paired paths. Save compact
histories/native geometry, initial/final checkpoints, selected active-generation
checkpoints, and one rolling checkpoint overwritten only within this new attempt.
All new simulation output goes to data4 under `studies/fresh-regulatory-pilot`.
Protocol, seed inventory, input/source hashes and the numerical environment are
pinned before launch. No old simulation or manuscript file is changed.
