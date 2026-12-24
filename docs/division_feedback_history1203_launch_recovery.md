# History1203 launch recovery: audit helper identity

The scientific [replication protocol](division_feedback_history1203.md) is
unchanged. The first startup attempt was stopped before any production path or
CPU reference, after a read-only import check exposed a remaining reporting bug.
Its full directory, status, partial validation checkpoint/scratch and log are
preserved under `studies/whole-generation-feedback-h1203`.

When `run.py` executes as a command, importing it again as module `run` can
create a distinct reference-helper object. The first scoped writer patched
the command's helper, while the numerical audit used its own imported helper.
This could bypass NumPy-scalar serialization handling at the final audit.

The recovery scopes the writer on **the actual audit module's helper object**.
Its output allowlist, no-overwrite check, JSON-native value conversion and
writer restoration remain identical. A real subprocess regression executes
the review CLI, explicitly requires distinct helper objects and verifies that
false NumPy-valued gates remain false in both reports. The failure of this
test would stop launch. No scientific integration is used by the regression.

All force/transport/chemical equations, worker updates, source checkpoints,
random draws, timesteps, division schedule, limits, outcome thresholds and
reference solvers are unchanged. The original audit/reference/assessment
equation files remain byte-identical. Actual-state validation restarts from
the intact registered entries in a new output root; no incomplete startup
checkpoint is used as a scientific source.

New stage: `archive/study-runs/2026-11-06-division-feedback-1203-launch-recovery`.
Data: `/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/whole-generation-feedback-h1203-launch-recovery`.
Service: `embryo-division-feedback-h1203-recovery-20261106.service`.
This is an operational correction, not another history or a changed assay.
