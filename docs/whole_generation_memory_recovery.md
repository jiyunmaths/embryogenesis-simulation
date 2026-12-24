# Memory recovery for the whole-generation pilot

Registered 4 November 2026, after the
[interrupted 61-cell run](whole_generation_formation_assessment.md).
The scientific [protocol](whole_generation_formation.md), equations,
precision, timestep pair, due-time schedule, t=20.7 generation deadline,
t=24 endpoint and acceptance thresholds are unchanged. Preserve every
original file, failure and accepted control. No additional history is queued.

## Isolated implementation change

`MemoryProliferationGpu` is a separately named backend. It inherits the
existing force, polarity, cleavage, partition, transport and regulatory
arithmetic. It deletes completed force temporaries before birth dispatch,
releases replaceable workspaces before allocating their larger replacements,
and returns unused cached memory to CUDA at workspace allocation. Physical
state, phase carry, corrections, amounts and budgets are retained. Cache
release does not occur at every timestep. Historical adapters stay unchanged.

New checkpoints name the new backend and its provenance. Import of a complete
v1 checkpoint is explicit and uses its original provenance validator; files
are never relabeled in place. The recovery worker records the primary failure
and allocation statistics without trying to serialize an object interrupted
inside a birth. Intact milestone checkpoints remain separate candidates.

## Mandatory qualification before scientific paths

1. Focused tests check identical arithmetic after removing the temporary
   deletions, inherited birth operations, workspace release order, explicit
   checkpoint provenance and original force agreement at counts 32 through 64.
2. At both original 32-cell entries and the saved 56-cell checkpoint, compare
   v1 and the new adapter serially at the start and after every one of eight
   steps. Require exact complete fingerprints, including visible phase,
   carry, corrections, native history, capacities, budgets, event maps and RNGs.
3. Validate the converted 56-cell checkpoint with full live/restored equality,
   eight-step exact replay and the existing original-force prefix gate.
4. Continue that actual 56-cell state through all eight remaining births.
   Require 64 cells, 63 total completed births, no active furrows and completion
   by t=20.7. Retain all per-step physical gates and amount/event budgets.
   Existing partial observations and completed birth records after t=19.70
   must reproduce exactly; require at least four shared observations. Record
   GPU allocated/reserved peaks and require at least 512 MiB below total
   device capacity at the peak reserved allocation. This is an engineering
   capacity check, not an additional independent scientific trajectory.
5. Validate the actual 64-cell checkpoint serially with the same exact replay
   and original-force prefix checks. Any failure stops the pipeline.

## Complete the original scientific comparison

Only after qualification passes, run **two complete division trajectories
from their original t=16.2 entries**, rather than splice the interrupted
trajectory into a new scientific record. This directly records every
per-step quality extremum, all 161 observations and all native geometry
knots. Retain the original nine milestone/active/final checkpoint probes.
Reuse the two accepted no-division paths, eight references, original-state
reproduction and control audit by hash; do not rerun or overwrite them.

Run the eight missing full-history division references with the original
Radau/BDF tolerances and maximum step, two single-thread CPU workers,
12-GiB address-space limits and a 48-GiB/no-swap service. The existing saved
array audit reconstructs the timestep pair, spectra, budgets, all birth maps,
formation overlap and all 128 delayed daughter observations. Keep whole-tissue
and selected-daughter gates separate; no favorable subset or weaker threshold
can repair a failed registered gate.

Save new data under
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/whole-generation-formation-h1203-memory-recovery`.
The original root is read-only evidence. Report one reused history, 1203;
engineering replays, clocks, branches and daughters are nested observations.
Qualification or launch does not establish formation, inheritance, sorting,
autonomous identity or a population success rate. Status belongs in the lab
notebook; final acceptance requires the completed references and audit.
