# Profile formation during a whole additional generation

This pilot advances from two selected mitoses to **one division of every
starting cell**, taking 32 cells to 64 during an asynchronous cleavage wave.
It asks whether regulatory coexistence can form while repeated births alter
the communication network, and how maternal profiles resolve or persist.
This is sustained division within a bounded wave, not unrestricted growth or
multigeneration inheritance.

## Source and fixed interventions

Reuse **history 1203, material feedback**, at **t=16.2**, with original
timesteps 0.000234375 and 0.0001171875, grid 120 cubed and extent 2.24. Use
the intact fresh-regulatory checkpoints already reconstructed and exactly
validated in the sparse-division study; do not reconstruct a state from
diagnostics. All 32 entry cells are intermediate at every profile threshold,
but retain their inherited chemical differences. Preserve every amount,
capacity, correction, budget, polarity, geometry epoch and RNG. This adds
zero independent histories.

Compare no further division with a whole-generation continuation. Select
**all 32 five-bit lineage addresses**, without later profiles. Assign due
times 16.5, 16.6, ..., 19.6 by a fixed NumPy `default_rng(1203064)` permutation
of ranks over sorted addresses. The schedule does not read chemistry,
geometry or observed onset. Its broad timing window is a supplied experimental
intervention, not a model prediction of cell-cycle timing. New daughters
cannot redivide. All 32 births must complete by **20.7**; preserve a missed
deadline without forcing abscission or extending the window.

Keep c_gamma=0.25, c_A=0.35, chi=0, zero partition noise, no growth, and
all accepted PyTorch/custom CUDA force, polarity, ring, transport and
conservative birth equations. Division redistributes existing target volume;
it does not synthesize biomass. Continue to **t=24**, observing every 0.15,
with a matched no-division arm at both clocks.

## Registered outcomes

Retain the preceding primary definition: N-high/G-high coexistence at
threshold **0.2/0.8**, sustained for at least one model-time unit. Full overlap
requires onset and confirmation during active cytokinesis, confirmation
before the last new birth, and agreement at both clocks. Record actual
births within the interval, active-furrow counts and cell counts. Completion
of the whole generation additionally requires all 32 distinct starting
mothers to divide exactly once and 64 living cells with no active furrow
at the endpoint. Numerical acceptance does not require a positive overlap
outcome.

Report thresholds 0.15/0.85 and 0.25/0.75 separately, including negative
or partial overlap. Compare onset/confirmation with no division at the
0.15 observation resolution; report continuous contrast, composition,
transport spectra, axis ratio and correlation with/without sister contacts.
Changed cell counts alter equal-cell distributions, so distribution changes
alone do not establish altered behavior of corresponding cells or sorting.

For all 32 families, classify the actual maternal state immediately before
birth and record both daughter states at the first saved observations at
least one and three units after birth. Report all 128 delayed records,
intermediate-mother exclusions, switches and censoring, with no-division
maternal counterparts. Do not count resolving daughters of intermediate
mothers as successful resolved-profile inheritance. No successful-family
subset is selected after outcomes. Report whole-tissue and all-new-daughter
trajectory qualification separately from aggregate formation; failed cellwise
gates leave individual-transition/retention conclusions descriptive.

## Capacity, numerical gates and execution

Before launch, require a full-grid synthetic 63-to-64 birth capacity test,
focused schedule/checkpoint tests, and original-versus-optimized force checks
at **every count 32 through 64**. Synthetic states are capacity references,
not developmental evidence. Estimated daughter resolution from half-volume
source cells is only a screen; actual per-step radii must remain >=4 voxels.
Do not coarsen the grid to fit memory.

The new adapter changes count validation and the declared due-time schedule,
not physical equations. Historical adapters and checkpoint formats remain
unchanged. At the actual entry, require original-versus-new continuation and
complete checkpoint/restart equality. The no-division paths must pass their
references/audit and exactly reproduce the original full t=0–24 observations,
physical/regulatory/native endpoint state and occupied field, normalizing
only due times, before the whole-generation arm starts.

Record checkpoints at the initial/final states, completed counts 40/48/56/64
and active furrows at or after 16.8/18.0/19.5. All checkpoints require complete
live/restored equality, eight-step exact replay and original-force prefix
errors <1e-5. Run these probes serially after releasing the production GPU
state, to avoid multiple resident 64-cell copies. Lossless temporary visible-
phase/carry snapshots permit the same prefix comparisons; preserve failed
probe scratch and remove only successful temporary snapshots.

Retain all previous physical and accuracy gates: volume error <5%, radius
>=4 voxels, connected nondividing cells and transport graph, boundary
occupancy <0.01, zero clipping, positive chemistry, conservative amount/
capacity transfer, cumulative budgets, chemical-substep and paired mechanics-
clock checks. Independent full-history Radau/BDF references use rtol
1e-12/1e-13, atol=rtol/100 and maximum step 0.0046875. Require native solver
log disagreement <1e-5 and online/reference log disagreement <0.001. Each
no-division reference has 31 birth maps; each division reference has 63.
Each path retains 161 observations and all native geometry knots.

The fixed scope is **four scientific GPU paths, sixteen independent CPU
references, twenty-four solver comparisons and two branch audits**. No source
reconstruction is needed; actual-entry validation is required. Use one GTX
1080 Ti path and two single-thread CPU reference workers, with 48-GiB/no-swap
service and 12-GiB per-reference address-space limits. Fail closed without
relaxing gates, extending the horizon, replacing failed mothers or queuing
another history. Save new data under
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/whole-generation-formation-h1203`.

This is one reused history, one specified division wave and one mechanical
condition. It does not establish a population success rate, general 64-cell
convergence, a tissue continuum, polarity necessity, biological identity or
autonomous multigeneration memory. Run status belongs in the lab notebook.
