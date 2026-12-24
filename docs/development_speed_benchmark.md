# Developmental GPU acceleration benchmark

The user stopped `embryo-division-feedback-h1203-recovery-20261106.service`
to validate acceleration before continuing science. Its output is preserved,
with `termination.json` recording the last progress and the latest checkpoint
at t=20.7. This is an interruption, not a failed scientific outcome or a
completed history-1203 assessment. Do not resume it automatically.

## Candidates

Use Python/PyTorch arrays and isolated CUDA C++ kernels. Original scientific
modules, equations, timestep, phase carry, amount corrections, conservative
transport, mechanical checks and division laws remain unchanged.

1. **Rank-two adhesion.** For off-diagonal adhesion
   $A_{ij}=A_0(1+\beta r_i r_j)$, where
   $r_i=\tanh[\log(N_i/N_*)]$ and $\beta$ is the ramped adhesion contrast,
   define $S_0(x)=\sum_j s_j(x)$ and $S_1(x)=\sum_j r_j s_j(x)$.
   The attraction field is

   $$
   F_i(x)=A_0\left[S_0(x)+\beta r_iS_1(x)
       -(1+\beta r_i^2)s_i(x)\right].
   $$

   Here $s_i$ is the existing `shell2` array. The subtraction removes the
   diagonal. This reduces arithmetic from $O(N^2M)$ to $O(NM)$ for $M$ voxels,
   including activity-dependent adhesion. Floating-point summation changes;
   mathematical equivalence does not imply bitwise identical trajectories.

2. **Batched pressure projection.** Compute each dividing mother's volume
   and Newton derivative in fused reductions. Process active mothers together,
   check convergence once per batch iteration, and preserve converged mothers'
   shifts. Keep the existing 20-iteration limit, $10^{-7}$ relative volume
   tolerance, $10^{-12}$ slope bound and float32-visible/float64-carry storage.
   This changes reduction order but does not loosen the projection tolerance.

## Registered comparison

The protocol is saved before timing under
`/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/2026-11-06-development-speed`.
The isolated source is in `archive/benchmarks/2026-11-06-development-speed`.

Use existing history-1202 material-feedback checkpoints at both clocks:

| Starting state | Time | Cells | Active mothers |
| --- | ---: | ---: | ---: |
| Initial | 16.2 | 32 | 0 |
| Active middle wave | 18.0 | 38 | 10 |
| Active late wave | 19.5 | 53 | 10 |
| Completed wave | about 20.5003 | 64 | 0 |

Compare baseline, adhesion-only, projection-only and combined candidates.
Each arm independently restores the same source, warms for five checked
steps and times 32 checked steps. Three rounds alternate arm order after the
first baseline snapshot. CUDA synchronization brackets wall timing. Large
simulators execute serially to respect the 64-cell memory limit. Checkpoint
restore, comparisons and output are excluded from step timing; no total-study
speedup is inferred. The first reference snapshot is reused only for identical
starting data and step counts. Compare the full effective spatial phase at
the short-path endpoints and small diagnostics in every arm and round.

The combined candidate additionally follows a 0.12-unit moving window from
t=18 at each clock (512/1024 steps). Both windows must cross an actual birth.
Compare chemistry, transport, volume and polarity every 64 steps and full
phase at the endpoint. Event IDs, ordering and times must agree exactly.
Require exact eight-step continuation from each distinct candidate checkpoint,
including RNGs, corrections, geometry epochs and diagnostics. Candidate
checkpoints have a distinct backend name and provenance; baseline restoration
must not silently treat them as scientific baseline checkpoints.

Numerical comparison limits are $10^{-5}$ for maximum chemical log difference,
relative volume/transport and absolute polarity difference; $2\times10^{-5}$
for visible/effective phase. Retain every-step original positivity, 5% volume,
four-voxel radius, zero-clipping and legacy amount checks, regulatory source/loss
budgets and original birth gates. Passing the comparison is short-path
engineering acceptance, not a new timestep-convergence or full-development
scientific qualification, and does not expand the original history's claims.

The initial CUDA component and isolation checks passed: 24 tests. These include
nonconstant adhesion, empty and isolated shell support, positive/negative
projection corrections, nonzero phase carry and unchanged inactive cells.
The [completed assessment](development_speed_assessment.md) reports all eight
timing contexts, both birth-crossing/restart comparisons and two additional
64-step feedback-OFF controls as passing. The latter include the stopped
history1203 checkpoint and have their own saved protocol; their single paired
timings are excluded from the repeated-timing speedup range. No production
switch or scientific-study resumption is automatic.
