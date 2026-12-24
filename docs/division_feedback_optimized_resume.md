# History1203 feedback-withdrawal continuation with explicit acceleration

Resume the interrupted registered comparison. Preserve the completed fine
no-division OFF path, resume refined no-division OFF from its intact t=20.7
checkpoint, and run the two OFF32-to-64 waves from the original t=16.2 entries.
Keep the original four ON paths and16 ON references unchanged. No additional
history, parameter choice, chemistry/geometry reset or duration extension is
introduced. The primary family-Moran interaction,0.01 floor, five-times
uncertainty rule, individual-cell exclusions and every numerical limit stay
as registered in [the original replication](division_feedback_history1203.md).

## Numerical implementation transition

Select the combined rank-two adhesion and batched pressure-projection
implementation from the [accepted engineering screen](development_speed_assessment.md).
Its explicit checkpoint backend remains
`benchmark-development-rank2-batched-projection-v1`; do not relabel it as the
original backend or alter the frozen benchmark source. The equations, phase
carry, amount corrections, diffusion operator, timestep and division laws are
unchanged. Summation order changes. Short-path engineering acceptance does
not establish full-development equivalence; the remaining scientific windows
still require their registered clock, solver and saved-data audits.

Execution epochs are recorded in the new protocol:

| OFF path | Original backend | Faster implementation |
| --- | --- | --- |
| No division, fine | Through t=24; reuse complete path | None |
| No division, refined | Through intact t=20.7 checkpoint | t=20.7–24 |
| Division, both clocks | Through t=16.2 common entry | t=16.2–24 |

Before production, validate all three actual method-transition states. Require
unchanged full-state fingerprints at conversion, exact checkpoint/replay and
eight-step comparisons with the complete original arithmetic, including its
adhesion and projection. Keep the original actual-entry validation as evidence
for the registered t=16.2 intervention. Run the original checkpoint milestones
during production with the extended validator; do not relax the prefix limit.

Retain the complete native geometry/capacity/chemical histories in the resumed
checkpoint. Trim observations exactly to t=20.7 and verify the restored row
before advancing. Never duplicate that observation or append the later
observations of the stopped path as candidate results. Instead compare every
overlapping candidate observation through t=21.6 against those retained
original-backend data. Require the same IDs/profiles and chemical log,
relative volume/transport/axis and absolute polarity errors below1e-5.

The interrupted worker did not checkpoint its running mechanical extrema.
The resume therefore reports explicitly labeled conservative prefix bounds:
volume error is no greater than the largest float below0.05, and radius is
at least four voxels, certified by the retained every-step passing screens
and user-stop record after the checkpoint. These are not invented measured
extrema. All continued steps retain the original screens. Chemistry maxima
are reconstructed from retained observations and accepted entry evidence.

## Execution and acceptance

Data: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/whole-generation-feedback-h1203-optimized-resume`.
Source: `archive/study-runs/2026-11-06-division-feedback-1203-optimized-resume`.
Leave the interrupted output and its termination record intact. Reuse the
completed OFF fine path by a read-only directory link. Store every new
checkpoint, observation, reference and audit in the new root.

Use one GPU path at a time on the GTX1080Ti and two single-thread independent
CPU-reference workers under the existing48GiB/zero-swap cap. Pipeline the
references of each completed path while the GPU advances later paths; the
completed fine path's references can begin during source-transition checks.
Keep all16 new references, independent Radau/BDF tolerance comparisons,
full-window clock comparisons and the independent factorial assessment.
No further scientific experiment is queued automatically.
