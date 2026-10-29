# Moving-mechanics reporting recovery

The original run stopped at 21:32 EDT on 27 October 2026 after reaching the
23rd path's endpoint. `stable_contact_changes` returned tuples containing
NumPy `int64` indices when the first durable contact loss appeared. The JSON
writer rejected those indices. The traceback places the error in report
serialization, after the endpoint checkpoint and eight-step restart probe.

The repair converts only gained/lost contact indices to Python integers.
The regression test now serializes a report with both a gained and a lost
contact. All 27 mechanics, local-screen and checkpoint-writer tests pass.
No equations, integration code, thresholds, source states or horizons changed.
The original runner and tests are preserved in the existing
[source snapshot](../archive/study-source-snapshots/2026-10-27-moving-mechanics/).

The [recovery script](../archive/study-reviews/2026-10-27-moving-mechanics/reporting_recovery.py)
verifies that the runner differs only in those two integer conversions,
checks all other source/input hashes, and verifies the 22 completed history
and endpoint hashes before preparing a separate recovery directory:

`/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/moving-mechanics-reporting-recovery`

The original study, failure report and checkpoints remain unchanged.
Completed paths are referenced by symlinks. The last refined path receives
its own small history/progress copies and references its original elapsed-six
checkpoint. It is the only scientific trajectory resumed.

For history 1103 combined at the coarser timestep, recovery restored the
original **t=318 endpoint**, checked its observations, repeated the exact
eight-step restart probe, and confirmed exact agreement with the saved
post-probe failure state. The latter is at t=318.015 and is **not** used as the
scientific endpoint. The reconstructed report identifies one lost contact,
between cell IDs 21 and 28, and no gained contact. Its duration records the
available integration timing only; lost report-writing timing is not invented.

The [recovery launch](moving_mechanics_recovery_launch.json) began at 23:19:52
EDT on 27 October. After endpoint verification, the final registered refined
path began at approximately 23:20. Its existing elapsed-six state continues
to elapsed sixty, followed by the original full-window timestep gates and
scientific screens. No additional experiment or longer horizon is launched.

At 23:22 EDT it had reached elapsed 9/60 with passing recorded physical
checks. The observed pace suggests completion around midnight EDT, subject
to the remaining gates. Final scientific acceptance remains pending.
