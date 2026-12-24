# Moving-cap failure records

`benchmarks/rim_case_journal.py` records the progress of each path in a
separate, uniquely reserved journal. The new shape/volume runner creates the
journal before constructing the fixture. It records the initial state, each
accepted state before its intersection and geometry audit, and the state after
that audit. A snapshot contains the most recent state, clock, cell faces,
interface faces and target volumes; it is **not a restart checkpoint**. Case
parameters and hashes of the protocol and model sources are in its manifest.

Each snapshot is written beside its destination, flushed and renamed before
the manifest is atomically replaced. Both files and the containing directory
are synchronized. The manifest contains the checkpoint filename, SHA-256,
phase and progress, including accepted-step records and audit results. Use
`read_verified_checkpoint` to check its hash and read the arrays; callers
must still inspect the status, phase, saved records and scientific gates. A
checkpoint with phase `accepted_unaudited` has not passed the frame audit.

Unexpected Python exceptions are logged as failures and re-raised. Normal
termination must explicitly record Boolean path gates, and a path with a
failed gate has status `failed`. A per-path `completed` status does **not**
imply that the experiment's mesh, timestep or paired-response comparisons
passed. Abrupt process termination may leave a `running` manifest and orphan
temporary or snapshot files; it must never be treated as a successful run.
There is no automatic resume or automatic interpretation of an earlier
audited snapshot. A full filesystem or other I/O failure can prevent the
failure record itself from being written; the previously committed manifest
remains the only supported record in that case.

The production runner stores only the latest state in each immutable
checkpoint, so checkpoint storage grows linearly with the number of saved
steps, rather than with the square of that number. The completed trajectory
is separately saved as a full array. Exact disk usage depends on compression,
mesh size and the number of rejected and accepted steps.

Fault-injection tests cover initialization, step and post-step audit errors
in the actual runner, including recovery of step attempts. Additional tests
cover corruption and loss of the latest snapshot; `SIGKILL` during
initialization, after an audited or unaudited checkpoint, and immediately
before the snapshot or manifest rename; and a failed manifest write. These
tests do not prove behavior under arbitrary hardware or power failures.
